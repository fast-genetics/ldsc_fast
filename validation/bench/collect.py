#!/usr/bin/env python3
"""Collect the timed runs of the public campaign into one table and print the tables of
docs/BENCHMARKS.md.

  collect.py RESULTS_DIR OUT.tsv

RESULTS_DIR holds l2/, reg/, part/ and part2/ as the campaign scripts leave them: usage*.tsv
written by validation/sampled.py, whose rows "LABEL end WALL CPU PEAK_MB" are the totals of
a run (CPU = user + system seconds of the program and everything it started).

Four programs are told apart by the label of a run:
  orig     the original, reference installation (netlib BLAS/LAPACK): the one whose output
           is the answer key
  pip      the original as `pip install` gives it (numpy and scipy on OpenBLAS), one thread
  exact    ldsc_fast --exact
  default  ldsc_fast
A stage that was timed again with a newer build of ldsc_fast is listed in SOURCES with the
file of the newest timing; the older files stay in the results directory and are not read.

The stage l2_wall is the LD scores once more, one run at a time on the idle machine: the pip
original, ldsc_fast --exact and ldsc_fast on one thread, and ldsc_fast on four threads
(l2/usage_w_*.tsv). The stage l2 ran three chromosomes at once, each on its own core, and
is the only one with the reference installation."""
import os, sys
res, out = sys.argv[1:3]
FAST4 = "ldsc_fast, 4 threads"
NAMES = {"orig": "ldsc, reference BLAS", "pip": "ldsc, pip (OpenBLAS)", "exact": "ldsc_fast --exact", "default": "ldsc_fast", "port": "ldsc_fast"}
ORDER = ["ldsc, reference BLAS", "ldsc, pip (OpenBLAS)", "ldsc_fast --exact", "ldsc_fast"]
# (stage, file, the programs taken from it)
SOURCES = [("l2", "usage_orig.tsv", {"orig"}), ("l2", "usage_pip.tsv", {"pip"}), ("l2", "usage10_exact.tsv", {"exact"}), ("l2", "usage10_default.tsv", {"default"}),
           ("reg", "usage.tsv", {"orig"}), ("reg", "usage_pip.tsv", {"pip"}), ("reg", "usage9.tsv", {"exact", "default"}),
           ("l2_wall", "usage_w_pip.tsv", {"pip"}), ("l2_wall", "usage_w_exact.tsv", {"exact"}), ("l2_wall", "usage_w_t1b.tsv", {"default"}), ("l2_wall", "usage_w_t4b.tsv", {"t4"}),
           ("part", "usage.tsv", {"annot"}),
           ("part2", "usage.tsv", {"orig"}), ("part2", "usage10.tsv", {"exact", "default"}), ("part2", "usage9.tsv", {"exact", "default"}), ("part2", "usage_pip.tsv", {"pip"})]
rows = []
for stage, name, take in SOURCES:
    f = os.path.join(res, "l2" if stage == "l2_wall" else stage, name)
    if not os.path.exists(f): print(f"(missing: {stage}/{name})", file=sys.stderr); continue
    for line in open(f):
        t = line.rstrip("\n").split("\t")
        if len(t) < 5 or t[1] != "end": continue
        parts = t[0].split("_")
        kind = next((p for p in parts[:2] if p in NAMES), None)
        if kind is None: continue
        first = parts[0]
        if "annot" in take: ok = first == "annot"
        else: ok = kind in take or "t4" in take
        if ok: rows.append((stage, t[0], FAST4 if "t4" in take else NAMES[kind], float(t[2]), float(t[3]), float(t[4])))
with open(out, "w") as f:
    f.write("stage\trun\tprogram\twall_s\tcpu_s\tpeak_mb\n")
    for r in rows: f.write("\t".join(str(x) for x in r) + "\n")
def total(stage, key):
    sel = {}
    for s, label, prog, wall, cpu, peak in rows:
        if s == stage and key(label):
            a = sel.setdefault(prog, [0, 0.0, 0.0, 0.0]); a[0] += 1; a[1] += cpu; a[2] += wall; a[3] = max(a[3], peak)
    return sel
def num(x): return f"{x:,.0f}" if x >= 100 else f"{x:.1f}"
def show(title, stage, key):
    t = total(stage, key)
    if not t: return
    n = max(a[0] for a in t.values())
    ref, pip = t.get(ORDER[0]), t.get(ORDER[1])
    print(f"\n{title}: {n} runs\n")
    print("| Program | CPU s | times less than pip | times less than reference | wall s | largest peak GB |\n|---|---:|---:|---:|---:|---:|")
    for p in ORDER:
        if p not in t: continue
        a = t[p]; r = lambda b: f"{b[1] / a[1]:.1f}" if b and b[0] == a[0] else ""
        print(f"| {p} | {num(a[1])} | {r(pip)} | {r(ref)} | {num(a[2])} | {a[3] / 1024:.2f} |")
show("LD scores, 22 chromosomes, three runs at a time (each on its own core)", "l2", lambda l: True)
w = total("l2_wall", lambda l: True)
if w:
    print("\nLD scores, 22 chromosomes, one run at a time\n\n| Program | threads | wall s | times faster than pip | CPU s | times less than pip | largest peak GB |\n|---|---:|---:|---:|---:|---:|---:|")
    for p, th in [(ORDER[1], 1), (ORDER[2], 1), (ORDER[3], 1), (FAST4, 4)]:
        if p in w: a = w[p]; print(f"| {p.replace(', 4 threads', '')} | {th} | {num(a[2])} | {w[ORDER[1]][2] / a[2]:.1f} | {num(a[1])} | {w[ORDER[1]][1] / a[1]:.1f} | {a[3] / 1024:.2f} |")
show("munge_sumstats, four GWAS", "reg", lambda l: l.startswith("munge"))
show("--h2, four traits in four variants", "reg", lambda l: l.startswith("h2"))
show("--rg, four traits, five calls", "reg", lambda l: l.startswith("rg"))
show("LD scores with three annotations, chromosomes 20 to 22", "part2", lambda l: l.startswith("l2"))
show("partitioned --h2 with --overlap-annot, four traits", "part2", lambda l: l.startswith("h2"))
show("--h2-cts, two traits (the original with its line corrected)", "part2", lambda l: l.startswith("cts"))
show("make_annot, chromosomes 20 to 22, two BED files", "part", lambda l: l.startswith("annot") and l.rsplit("_", 1)[1] in ("20", "21", "22"))
print("\nLD scores by chromosome, CPU seconds:\n\n| chr | reference | pip | --exact | default | peak GB, pip | peak GB, default |\n|---:|---:|---:|---:|---:|---:|---:|")
by = {}
for s, label, prog, wall, cpu, peak in rows:
    if s == "l2": by.setdefault(int(label.rsplit("_", 1)[1]), {})[prog] = (cpu, peak)
for c in sorted(by):
    b = by[c]; g = lambda p, k: (f"{b[p][k]:,.0f}" if k == 0 else f"{b[p][k] / 1024:.2f}") if p in b else ""
    print(f"| {c} | {g(ORDER[0], 0)} | {g(ORDER[1], 0)} | {g(ORDER[2], 0)} | {g(ORDER[3], 0)} | {g(ORDER[1], 1)} | {g(ORDER[3], 1)} |")
