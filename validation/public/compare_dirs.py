#!/usr/bin/env python3
"""Compare what the original and ldsc_fast wrote, directory by directory.

  compare_dirs.py ORIG_DIR EXACT_DIR DEFAULT_DIR [ORIG_DIR EXACT_DIR DEFAULT_DIR ...]

Every file of ORIG_DIR is compared with the file of the same name in EXACT_DIR, byte for byte
(.gz decompressed; in a .log the two lines with a time and the names of the directories are
masked), and the files of EXACT_DIR with those of DEFAULT_DIR, counting the lines that differ."""
import gzip, os, re, sys
TIME = re.compile(r"^(Beginning analysis at |Analysis finished at |Total time elapsed: |Conversion finished at ).*$", re.M)
def content(path, names):
    raw = open(path, "rb").read()
    if path.endswith(".gz"): raw = gzip.decompress(raw)
    t = raw.decode("utf-8", "replace")
    if path.endswith(".log"):
        t = TIME.sub(lambda m: m.group(1) + "<time>", t)
        for n in names: t = t.replace(n, "<dir>")
    return t
a = sys.argv[1:]
tot = same = 0
for k in range(0, len(a), 3):
    o, e, d = a[k:k + 3]
    files = sorted(os.listdir(o)); ident = 0; diffs = []; dlines = 0; dfiles = 0
    for f in files:
        co = content(os.path.join(o, f), (o, e, d))
        pe, pd_ = os.path.join(e, f), os.path.join(d, f)
        if not os.path.exists(pe): diffs.append(f + " (not written)"); continue
        ce = content(pe, (o, e, d))
        if co == ce: ident += 1
        else:
            lo, le = co.split("\n"), ce.split("\n"); i = next((i for i, (x, y) in enumerate(zip(lo, le)) if x != y), min(len(lo), len(le)))
            diffs.append(f"{f} line {i + 1}: '{(le[i] if i < len(le) else '<end>')[:100]}' against '{(lo[i] if i < len(lo) else '<end>')[:100]}'")
        if os.path.exists(pd_):
            cd = content(pd_, (o, e, d))
            if cd != ce: dfiles += 1; dlines += sum(1 for x, y in zip(ce.split("\n"), cd.split("\n")) if x != y) + abs(ce.count("\n") - cd.count("\n"))
    tot += len(files); same += ident
    print(f"{o} against {e}: {len(files)} files, {ident} identical, {len(diffs)} different; default mode against exact: {dfiles} files with {dlines} differing lines")
    for x in diffs[:10]: print("   ", x)
print(f"total: {same} of {tot} files of the original identical in exact mode")
