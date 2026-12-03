#!/usr/bin/env python3
"""Development aid: run ldsc_fast on the calls of the bundled answer key and compare what it
writes with what the original wrote (cargo test does the same; this prints more).
  run_port.py BINARY tests/golden WORKDIR [name-prefix ...] [--only-files SUFFIX,...]"""
import bz2, gzip, os, re, shutil, subprocess, sys
binary, root, work = sys.argv[1:4]
sel = [a for a in sys.argv[4:] if not a.startswith("--")]
only = [a.split("=", 1)[1].split(",") for a in sys.argv[4:] if a.startswith("--only-files=")]
only = only[0] if only else None
TIME = re.compile(r"^(Beginning analysis at |Analysis finished at |Total time elapsed: |Conversion finished at ).*$", re.M)
def mask(text):
    text = TIME.sub(lambda m: m.group(1) + "<time>", text)
    out, skip = [], False
    for line in text.split("\n"):
        if line.startswith("Traceback (most recent call last):"): skip = True; out.append(line); continue
        if skip and (line.startswith(" ") or line == ""): continue
        skip = False; out.append(line)
    return "\n".join(out)
def content(path):
    raw = open(path, "rb").read()
    if path.endswith(".gz"): raw = gzip.decompress(raw)
    elif path.endswith(".bz2"): raw = bz2.decompress(raw)
    if path.endswith(".log"): raw = mask(raw.decode()).encode()
    return raw
if os.path.exists(work): shutil.move(work, work + ".old." + str(os.getpid()))
shutil.copytree(os.path.join(root, "data"), os.path.join(work, "data"))
for d in ("ld", "h2", "rg", "cts", "munge", "annot", "err"): os.makedirs(os.path.join(work, d))
# the calls of the original are compared in exact mode; those of the original with its three corrected lines in the default mode
PROG = {"ldsc": ["--exact"], "munge_sumstats": ["munge-sumstats", "--exact"], "make_annot": ["make-annot", "--exact"], "ldsc_fixed": [], "munge_sumstats_fixed": ["munge-sumstats"]}
n = ok = 0; bad = []
for line in open(os.path.join(root, "calls.tsv")).read().splitlines()[1:]:
    name, prog, args, status = line.split("\t")
    exp = os.path.join(root, "expected", name)
    chosen = not sel or any(name.startswith(s) for s in sel)
    if chosen:
        p = subprocess.run([binary] + PROG[prog] + args.split(), cwd=work, capture_output=True, text=True)
        n += 1; diffs = []
        if only is None:
            if p.returncode != int(status): diffs.append(f"exit status {p.returncode}, the original's {status}")
            if mask(p.stdout) != open(os.path.join(exp, "stdout.txt")).read(): diffs.append("standard output")
        for base, _, files in os.walk(os.path.join(exp, "files")):
            for f in files:
                rel = os.path.relpath(os.path.join(base, f), os.path.join(exp, "files"))
                if only is not None and not any(rel.endswith(s) for s in only): continue
                mine = os.path.join(work, rel)
                if not os.path.exists(mine): diffs.append(f"{rel}: not written"); continue
                a, b = content(mine), open(os.path.join(base, f), "rb").read()
                if a != b:
                    al, bl = a.split(b"\n"), b.split(b"\n")
                    k = next((i for i, (x, y) in enumerate(zip(al, bl)) if x != y), min(len(al), len(bl)))
                    diffs.append(f"{rel}: line {k + 1}: {al[k][:150] if k < len(al) else b'<end>'!r} against {bl[k][:150] if k < len(bl) else b'<end>'!r}")
        if diffs: bad.append((name, diffs))
        else: ok += 1
    # later calls read the original's files, whatever the port wrote
    for base, _, files in os.walk(os.path.join(exp, "files")):
        for f in files:
            rel = os.path.relpath(os.path.join(base, f), os.path.join(exp, "files")); dst = os.path.join(work, rel)
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            raw = open(os.path.join(base, f), "rb").read()
            if rel.endswith(".gz"):
                with gzip.open(dst, "wb") as g: g.write(raw)
            elif rel.endswith(".bz2"):
                with bz2.open(dst, "wb") as g: g.write(raw)
            else: open(dst, "wb").write(raw)
for name, diffs in bad[:40]:
    print(f"DIFFERENT {name}")
    for d in diffs[:4]: print("   ", d)
print(f"{n} calls: {ok} identical, {len(bad)} different")
