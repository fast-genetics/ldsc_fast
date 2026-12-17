#!/usr/bin/env python3
"""Compare what the original and ldsc_fast wrote, directory by directory.

  compare_dirs.py ORIG_DIR EXACT_DIR DEFAULT_DIR [ORIG_DIR EXACT_DIR DEFAULT_DIR ...]

Every file of ORIG_DIR is compared with the file of the same name in EXACT_DIR, byte for byte
(.gz decompressed; in a .log the two lines with a time and the names of the directories are
masked), and the files of EXACT_DIR with those of DEFAULT_DIR, counting the lines that differ."""
import argparse, gzip, os, re, sys
from itertools import zip_longest
TIME = re.compile(r"^(Beginning analysis at |Analysis finished at |Total time elapsed: |Conversion finished at ).*$", re.M)
def content(path, names):
    with open(path, "rb") as stream:
        raw = stream.read()
    if path.endswith(".gz"): raw = gzip.decompress(raw)
    if not raw: sys.exit(f"Empty output: {path}")
    t = raw.decode("utf-8", "surrogateescape")
    if path.endswith(".log"):
        t = TIME.sub(lambda m: m.group(1) + "<time>", t)
        for n in names: t = t.replace(n, "<dir>")
    return t

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--pip", action="store_true", help="report reference vs pip differences without requiring identity")
parser.add_argument("--corrected-default", action="append", default=[], metavar="DIR",
                    help="report differences for this corrected default directory (checked separately against the patched original)")
parser.add_argument("directories", nargs="+")
args = parser.parse_args()
a = args.directories
if len(a) % 3: parser.error("expected triples of original, exact and default directories")
failed = False
tot = same = 0
for k in range(0, len(a), 3):
    o, e, d = a[k:k + 3]
    files = set(os.listdir(o))
    for directory in (e, d):
        actual = set(os.listdir(directory))
        if files != actual:
            sys.exit(f"Different output sets in {o} and {directory}: "
                     f"missing in {directory}: {sorted(files - actual)}, extra in {directory}: {sorted(actual - files)}")
    if not files: sys.exit(f"No outputs to compare in {o}")
    ident = 0; diffs = []; dlines = 0; dfiles = 0
    for f in sorted(files):
        co = content(os.path.join(o, f), (o, e, d))
        pe, pd_ = os.path.join(e, f), os.path.join(d, f)
        ce = content(pe, (o, e, d))
        if co == ce: ident += 1
        else:
            lo, le = co.split("\n"), ce.split("\n"); i = next((i for i, (x, y) in enumerate(zip(lo, le)) if x != y), min(len(lo), len(le)))
            diffs.append(f"{f} line {i + 1}: '{(le[i] if i < len(le) else '<end>')[:100]}' against '{(lo[i] if i < len(lo) else '<end>')[:100]}'")
        cd = content(pd_, (o, e, d))
        if cd != ce:
            print(f"    {f} differs between {e} and {d}")
            if d not in args.corrected_default or not f.endswith((".log", ".sumstats.gz")):
                failed = True
            dfiles += 1
            dlines += sum(x != y for x, y in zip_longest(ce.splitlines(True), cd.splitlines(True)))
    if diffs and not args.pip:
        failed = True
    tot += len(files); same += ident
    print(f"{o} against {e}: {len(files)} files, {ident} identical, {len(diffs)} different; default mode against exact: {dfiles} files with {dlines} differing lines")
    for x in diffs[:10]: print("   ", x)
print(f"total: {same} of {tot} files of the original identical in exact mode")
sys.exit(int(failed))
