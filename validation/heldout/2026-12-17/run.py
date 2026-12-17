"""Run in a fresh directory with generate.py outputs, or replay against the locked oracle."""
from pathlib import Path
import gc
import io
import gzip
import hashlib
import json
import multiprocessing as mp
import os
import re
import runpy
import shutil
import subprocess
import sys
import traceback

os.environ.update(LC_ALL="C.UTF-8", OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1",
                  NPY_DISABLE_CPU_FEATURES="AVX512F AVX512CD AVX512_SKX AVX512_CLX AVX512_CNL AVX512_ICL AVX512_SPR")
root = Path.cwd()
orig = Path(os.environ.get("LDSC", "/opt/ldsc"))
calls = json.loads(Path("calls.json").read_text())
stage = sys.argv[1]
oracle = stage in ("pilot", "reference")
dest = root/stage
dest.mkdir()
binary = None if oracle else Path(sys.argv[2]).resolve()
inputs = root/"inputs"
chain = root/"reference"/"derived"
if oracle:
    chain = dest/"derived"
    chain.mkdir()


def sha(data):
    return hashlib.sha256(data).hexdigest()


def norm(b):
    b = re.sub(rb"^(?:Beginning analysis at |Analysis finished at |Conversion finished at |Total time elapsed: ).*\n", b"", b, flags=re.M)
    # Drop Python traceback frames, keeping the terminating exception.
    return re.sub(rb"^Traceback \(most recent call last\):\n(?:[ \t].*\n)+", b"", b, flags=re.M)


def read(path):
    raw = path.read_bytes()
    if path.suffix==".gz":
        return gzip.decompress(raw)
    if path.suffix==".log" or path.name=="stdout":
        return norm(raw)
    return raw


def hashes(folder):
    return {p.name:sha(read(p)) for p in sorted(folder.iterdir()) if p.name!="stderr"}


def invoke(folder, command, warm):
    with open(folder/"stdout","wb") as out, open(folder/"stderr","wb") as err:
        if not warm:
            rc = subprocess.run(command,cwd=folder,stdout=out,stderr=err).returncode
        else:
            # Each upstream script gets a fresh fork of the same parent with
            # pandas and SciPy loaded. Never import the LDSC modules in the parent.
            pid = os.fork()
            if pid == 0:
                os.chdir(folder)
                os.dup2(out.fileno(),1)
                os.dup2(err.fileno(),2)
                sys.argv = command[1:]
                sys.path.insert(0,str(orig))
                rc = 0
                try:
                    runpy.run_path(sys.argv[0], run_name="__main__")
                except SystemExit as e:
                    rc = e.code or 0
                except BaseException:
                    traceback.print_exc()
                    rc = 1
                for stream in gc.get_objects():
                    if isinstance(stream,io.TextIOWrapper) and not stream.closed and stream.writable():
                        stream.flush()
                sys.stdout.flush()
                sys.stderr.flush()
                os._exit(rc)
            rc = os.waitstatus_to_exitcode(os.waitpid(pid,0)[1])
    (folder/"exit").write_text(str(rc))
    if rc == 2:
        err = (folder/"stderr").read_bytes().splitlines()
        (folder/"argument").write_bytes(err[-1].split(b"error: ")[-1] if err else b"")


def one(call, mode, standalone=False):
    name, prog, args = call
    folder = dest/mode/name
    folder.mkdir(parents=True)
    for src in (inputs,chain):
        for p in src.iterdir():
            if (p.name in args or prog=="ldsc") and not (src==chain and p.name.startswith(args[-1])):
                (folder/p.name).symlink_to(p)
    if oracle:
        command = [sys.executable,str(orig/(prog+".py"))]+args
    else:
        command = [str(binary)]+([] if prog=="ldsc" else [prog.replace("_","-")])
        command += (["--exact"] if mode=="exact" else [])+args
    invoke(folder,command,oracle and not standalone)
    for p in folder.iterdir():
        if p.is_symlink():
            p.unlink()
    return folder


def reference(call):
    path = one(call, "ref")
    return [call,hashes(path)]


def compare(a,b):
    result = {}
    for k in sorted(set(a)|set(b)):
        if k=="stderr" or a.get(k)==b.get(k):
            continue
        if k not in a or k not in b:
            result[k] = "added" if k in b else "missing"
        else:
            x,y = a[k],b[k]
            n = next((i for i,(u,v) in enumerate(zip(x,y)) if u!=v),min(len(x),len(y)))
            result[k] = [n,x[n:n+32].decode(errors="replace"),y[n:n+32].decode(errors="replace")]
    return result


def contents(folder):
    return {p.name:read(p) for p in folder.iterdir() if p.name!="stderr"}


def replay(call):
    name = call[0]
    a = contents(root/"reference"/"ref"/name)
    b = contents(one(call,"exact"))
    c = contents(one(call,"default"))
    result = [name, compare(a,b), compare(b,c), compare(a,c)]
    if len(sys.argv)>3:
        for mode,d in (("exact",b),("default",c)):
            result.append(compare(contents(root/sys.argv[3]/mode/name),d))
    return result


def manifest(records):
    first = dict(inputs=hashes(inputs),derived=hashes(chain),
                 scripts={f:sha(Path(f).read_bytes()) for f in ("generate.py","run.py","simulate.py")})
    return "".join(json.dumps(line,sort_keys=True,separators=(",",":"))+"\n" for line in [first]+records).encode()


if __name__=="__main__":
    if oracle:
        import pandas
        import scipy.stats
        records = []
        for i,call in enumerate(calls[:6]):
            records.append(reference(call))
            folder = dest/"ref"/call[0]
            for p in folder.iterdir():
                if p.suffix in (".gz",".M",".M_5_50"):
                    shutil.copyfile(p,chain/p.name)
            if stage=="pilot":
                # Check both standalone repeatability and the fork optimisation.
                for mode in ["cold1","cold2"]:
                    cold = one(call,mode,True)
                    assert hashes(folder)==hashes(cold), compare(contents(folder),contents(cold))
            assert (folder/"exit").read_text()=="0", call
        with mp.get_context("fork").Pool(2) as pool:
            for i,r in enumerate(pool.imap(reference,calls[6:95 if stage=="pilot" else None])):
                records.append(r)
                if i%250==0:
                    print(i+7,flush=True)
        if stage=="reference":
            (dest/"manifest.jsonl").write_bytes(manifest(records))
    else:
        expected = (root/"reference"/"manifest.jsonl").read_bytes()
        assert sha(expected)==Path("digest").read_text().strip()
        records = [[c,hashes(root/"reference"/"ref"/c[0])] for c in calls]
        assert manifest(records)==expected
        probe = contents(root/"reference"/"ref"/"public")
        k = "thin.annot.gz"
        mutated = {**probe,k:probe[k][:10]+bytes([probe[k][10]^1])+probe[k][11:]}
        assert compare(probe,mutated)[k][0]==10
        digest = sha(binary.read_bytes())
        print(digest, "verified inputs, comparison and oracle, byte 10 detected",flush=True)
        (dest/"binary.sha256").write_text(digest+"\n")
        with mp.get_context("fork").Pool(2) as pool, open(dest/"results.jsonl","w") as out:
            for r in pool.imap(replay,calls):
                print(json.dumps(r,separators=(",",":")),file=out)
        assert digest==sha(binary.read_bytes())

