#!/usr/bin/env python3
"""Inputs of the public regression campaign.

  gwas_prep.py PANEL_PREFIX OUTDIR GWAS.h.tsv.gz [GWAS.h.tsv.gz ...]

PANEL_PREFIX with {chr}: the PLINK files of the reference panel per chromosome (ids
chrN:pos:ref:alt). Writes OUTDIR/regression.<chr>.snplist (every seventh SNP of the panel with
single-base alleles: the SNPs the regressions use, as HapMap 3 is used with the published LD
scores) and, for every GWAS Catalog harmonised table, OUTDIR/<accession>.raw.tsv.gz with the
columns SNP, A1 (effect allele), A2, BETA, SE, P and N for the variants of that list, named as
the panel names them (either order of the two alleles)."""
import gzip, os, sys
panel, out = sys.argv[1:3]
os.makedirs(out, exist_ok=True)
keep = set()
for c in range(1, 23):
    with open(panel.replace("{chr}", str(c)) + ".bim") as f, open(os.path.join(out, f"regression.{c}.snplist"), "w") as g:
        k = 0
        for line in f:
            t = line.split()
            if len(t[4]) == 1 and len(t[5]) == 1:
                k += 1
                if k % 7 == 0: keep.add(t[1]); g.write(t[1] + "\n")
print(len(keep), "regression SNPs", flush=True)
for path in sys.argv[3:]:
    acc = os.path.basename(path).split(".")[0]
    n_out = 0
    with gzip.open(path, "rt") as f, gzip.open(os.path.join(out, acc + ".raw.tsv.gz"), "wt", compresslevel=4) as g:
        h = f.readline().rstrip("\n").split("\t"); ix = {n: i for i, n in enumerate(h)}
        has_n = "n" in ix
        g.write("SNP\tA1\tA2\tBETA\tSE\tP" + ("\tN" if has_n else "") + "\n")
        for line in f:
            t = line.rstrip("\n").split("\t")
            c, pos, ea, oa = t[ix["chromosome"]], t[ix["base_pair_location"]], t[ix["effect_allele"]], t[ix["other_allele"]]
            a, b = f"chr{c}:{pos}:{oa}:{ea}", f"chr{c}:{pos}:{ea}:{oa}"
            snp = a if a in keep else b if b in keep else None
            if snp is None: continue
            g.write("\t".join([snp, ea, oa, t[ix["beta"]], t[ix["standard_error"]], t[ix["p_value"]]] + ([t[ix["n"]]] if has_n else [])) + "\n"); n_out += 1
    print(acc, n_out, "rows", "with N" if has_n else "without N", flush=True)
