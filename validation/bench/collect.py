#!/usr/bin/env python3
"""Collect the timed runs of the public campaign into one table and print the tables of
docs/BENCHMARKS.md.

  collect.py RESULTS_DIR OUT.tsv

RESULTS_DIR holds l2/, reg/ and part/ as the campaign scripts leave them: usage*.tsv written
by validation/sampled.py, whose rows "LABEL end WALL CPU PEAK_MB" are the totals of a run
(CPU = user + system seconds of the program and everything it started)."""
import csv, glob, os, sys
res, out = sys.argv[1:3]
rows = []
# Where a stage was timed again with a newer build of ldsc_fast, the newer file is taken for ldsc_fast
# (usage4_*, usage5.tsv) and the first one for the original only.
def newest(stage, name):
    return any(os.path.exists(os.path.join(res, stage, n)) for n in ("usage5.tsv",)) and name == "usage.tsv"
for f in sorted(glob.glob(os.path.join(res, "*", "usage*.tsv"))):
    stage, name = os.path.basename(os.path.dirname(f)), os.path.basename(f)
    if stage == "l2" and name == "usage_default.tsv" and os.path.exists(os.path.join(res, stage, "usage4_default.tsv")): continue
    for line in open(f):
        t = line.rstrip("\n").split("\t")
        if len(t) >= 5 and t[1] == "end":
            label = t[0]
            prog = "original" if "orig" in label.split("_")[:2] else "ldsc_fast --exact" if "exact" in label.split("_")[:2] else "ldsc_fast"
            if prog != "original" and newest(stage, name) and not label.startswith(("l2_", "annot_", "cts_")): continue
            rows.append((stage, label, prog, float(t[2]), float(t[3]), float(t[4])))
with open(out, "w") as f:
    f.write("stage\trun\tprogram\twall_s\tcpu_s\tpeak_mb\n")
    for r in rows: f.write("\t".join(str(x) for x in r) + "\n")
def total(stage, key):
    sel = {}
    for s, label, prog, wall, cpu, peak in rows:
        if s == stage and key(label):
            a = sel.setdefault(prog, [0, 0.0, 0.0, 0.0]); a[0] += 1; a[1] += cpu; a[2] += wall; a[3] = max(a[3], peak)
    return sel
def show(title, stage, key):
    t = total(stage, key)
    if "original" not in t: return
    o = t["original"]
    print(f"\n{title}: {o[0]} runs")
    print("| Program | CPU s | ratio | wall s | largest peak GB |\n|---|---:|---:|---:|---:|")
    for p in ("original", "ldsc_fast --exact", "ldsc_fast"):
        if p in t: a = t[p]; print(f"| {p} | {a[1]:,.0f} | {o[1] / a[1]:.1f} | {a[2]:,.0f} | {a[3] / 1024:.2f} |")
show("LD scores, 22 chromosomes", "l2", lambda l: True)
show("munge_sumstats, four GWAS", "reg", lambda l: l.startswith("munge"))
show("--h2, four traits in four variants", "reg", lambda l: l.startswith("h2"))
show("--rg, four traits, five calls", "reg", lambda l: l.startswith("rg"))
show("LD scores with three annotations, chromosomes 20 to 22", "part", lambda l: l.startswith("l2"))
show("partitioned --h2 with --overlap-annot, four traits", "part", lambda l: l.startswith("h2"))
show("make_annot, chromosomes 20 to 22, two BED files", "part", lambda l: l.startswith("annot") and l.rsplit("_", 1)[1] in ("20", "21", "22"))
print("\nLD scores by chromosome:\n| chr | original CPU s | --exact CPU s | default CPU s | original peak GB | default peak GB |\n|---:|---:|---:|---:|---:|---:|")
by = {}
for s, label, prog, wall, cpu, peak in rows:
    if s == "l2": by.setdefault(int(label.rsplit("_", 1)[1]), {})[prog] = (cpu, peak)
for c in sorted(by):
    b = by[c]; g = lambda p, k: (f"{b[p][k]:,.0f}" if k == 0 else f"{b[p][k] / 1024:.2f}") if p in b else ""
    print(f"| {c} | {g('original', 0)} | {g('ldsc_fast --exact', 0)} | {g('ldsc_fast', 0)} | {g('original', 1)} | {g('ldsc_fast', 1)} |")
