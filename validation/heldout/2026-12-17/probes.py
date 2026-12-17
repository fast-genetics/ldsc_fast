"""Reproduce parser issues with real analyses in addition to tests/cli.rs."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile

cases = [
    ("--bfile panel --l2 --unknown --out result", 2),
    ("--h2 t0 --ref-ld ref.8 --w-ld ref.8 --n-blocks 1__2 --out result", 2),
    ("--bfile panel --l2 --ld-wind-snps 20 --maf ._2 --out result", 2),
    ("--bfile panel --l2 --ld-wind-snps 20 --pq-exp -1e-3 --out result", 2),
    ("--bfile panel --l2 --ld-wind-snps 20 --pq-exp=-1e-3 --out result", 0),
    ("--h2 t0 --ref-ld ref.8 --w-ld ref.8 --n-blocks 1_2 --out result", 0),
]
exe = Path(sys.argv[1]).resolve()
python = exe.suffix==".py"
for mode in ([[]] if python else [[],["--exact"]]):
    for i,(args,status) in enumerate(cases):
        with tempfile.TemporaryDirectory(dir=".") as folder:
            for p in Path("inputs").iterdir():
                (Path(folder)/p.name).symlink_to(p.resolve())
            cmd = ([sys.executable] if python else [])+[str(exe)]+mode+args.split()
            r = subprocess.run(cmd,cwd=folder,capture_output=True,text=True)
            print(i,r.returncode,r.stderr.splitlines()[-1] if r.returncode else "accepted")
            if len(sys.argv)==2:
                assert r.returncode==status, args
                if i==0:
                    assert r.stderr.endswith("error: unrecognized arguments: --unknown\n")
