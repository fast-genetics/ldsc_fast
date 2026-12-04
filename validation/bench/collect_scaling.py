#!/usr/bin/env python3
"""The tables of "Time and memory as the problem grows" in docs/BENCHMARKS.md.

  collect_scaling.py RESULTS_DIR OUT.tsv

RESULTS_DIR is what scaling.sh leaves: usage.tsv (rows "LABEL end WALL CPU PEAK_MB" are the
totals of a run; labels are PROGRAM_SERIES_VALUE with PROGRAM pip, fast1 or fast4) and
compare.txt (per configuration: are the LD scores of the two programs the same file, and
the number of SNPs)."""
import sys
res, out = sys.argv[1:3]
runs, snps = {}, {}
for line in open(f"{res}/usage.tsv"):
    t = line.rstrip("\n").split("\t")
    if len(t) >= 5 and t[1] == "end":
        prog, series, value = t[0].split("_"); runs[(series, int(value), prog)] = (float(t[2]), float(t[3]), float(t[4]))
for line in open(f"{res}/compare.txt"):
    if line.startswith("==="): continue
    name, rest = line.split(": "); series, value = name.split("_"); w = rest.split()
    snps[(series, int(value))] = (w[0], int(w[1]))
with open(out, "w") as f:
    f.write("series\tvalue\tprogram\tthreads\twall_s\tcpu_s\tpeak_mb\tsnps\tld_scores\n")
    for (series, value, prog), (wall, cpu, peak) in sorted(runs.items()):
        s = snps[(series, value)]
        f.write(f"{series}\t{value}\t{'ldsc, pip (OpenBLAS)' if prog == 'pip' else 'ldsc_fast'}\t{4 if prog == 'fast4' else 1}\t{wall}\t{cpu}\t{peak}\t{s[1]}\t{s[0]}\n")
def table(series, head, four):
    print(f"\n| {head} | SNPs | ldsc CPU s | ldsc_fast CPU s | times less | " + ("ldsc_fast wall s, 4 threads | times faster than ldsc | " if four else "") + "ldsc peak GB | ldsc_fast peak GB |")
    print("|---:|---:|---:|---:|---:|" + ("---:|---:|" if four else "") + "---:|---:|")
    for value in sorted(v for (s, v) in snps if s == series):
        p, a = runs[(series, value, "pip")], runs[(series, value, "fast1")]
        extra = ""
        if four: b = runs[(series, value, "fast4")]; extra = f"{b[0]:.0f} | {p[0] / b[0]:.1f} | "
        print(f"| {value:,} | {snps[(series, value)][1]:,} | {p[1]:.0f} | {a[1]:.0f} | {p[1] / a[1]:.1f} | {extra}{p[2] / 1024:.2f} | {a[2] / 1024:.2f} |")
table("people", "People", True); table("window", "Window, kb", False); table("annot", "Annotations", False)
bad = [k for k, v in snps.items() if v[0] != "identical"]
print(f"\nLD scores of the two programs: {len(snps) - len(bad)} of {len(snps)} configurations the same file.")
