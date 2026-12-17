"""Optional check against the corrected upstream copy made by make_golden.py.

Run after the first replay with LDSC pointing to the corrected Python tree.
Use a new output directory for every run.
"""
import os
import sys
from pathlib import Path

import pandas
import scipy.stats

mode = sys.argv[1]
assert mode not in ("pilot","reference")
assert Path(os.environ["LDSC"]).name == "ldsc_patched"
sys.argv[1:] = ["corrected", "unused"]
import run

run.oracle = True
changed = {name for name, _, delta, *_ in map(run.json.loads, Path(mode,"results.jsonl").read_text().splitlines()) if delta}


def check(call):
    name = call[0]
    ref = run.one(call,"ref")
    trial = Path(mode,"default",name)
    return name, run.compare(run.contents(ref),run.contents(trial))


if __name__ == "__main__":
    with run.mp.get_context("fork").Pool(2) as pool:
        results = list(pool.imap(check, [c for c in run.calls if c[0] in changed]))
    assert len(results)==len(changed)==645
    differences = [(name,d) for name,d in results if d]
    print(len(results), "checked,", len(differences), "different",differences[:5])
    assert not differences
