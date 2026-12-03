#!/usr/bin/env python3
"""Synthetic input of the bundled answer key: a small reference panel in PLINK format on
three chromosomes, annotations, frequency files and lists. Deterministic (numpy's PCG64 with
fixed seeds); run inside the container of the original so that the numpy is the pinned one.

  python make_data.py OUTDIR

Writes OUTDIR/panel.<chr>.{bed,bim,fam,frq}, OUTDIR/annot.<chr>.annot.gz (four overlapping
annotations with the columns CHR BP SNP CM first), OUTDIR/thin.<chr>.annot (the same
without those columns), OUTDIR/cont.<chr>.cts (a continuous value per SNP),
OUTDIR/keep.txt, OUTDIR/extract.<chr>.txt, OUTDIR/print.<chr>.txt."""
import gzip, os, sys
import numpy as np

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
N = 122                                   # not a multiple of 4: the last byte of a SNP is padded
M = {1: 700, 2: 520, 3: 380}
BASES = "ACGT"

def write_bed(path, G):
    """G: variants x individuals, 0/1/2 copies of A2... as ldsc counts them, -1 missing"""
    code = np.array([0b00, 0b10, 0b11, 0b01], dtype=np.uint8)       # 0, 1, 2 copies; missing
    with open(path, "wb") as f:
        f.write(bytes([0x6C, 0x1B, 0x01]))
        for row in G:
            c = code[np.where(row < 0, 3, row)]
            pad = (-len(c)) % 4
            c = np.concatenate([c, np.zeros(pad, dtype=np.uint8)]).reshape(-1, 4)
            f.write((c[:, 0] | (c[:, 1] << 2) | (c[:, 2] << 4) | (c[:, 3] << 6)).astype(np.uint8).tobytes())

for chrom, m in M.items():
    rng = np.random.default_rng(1000 + chrom)
    f = rng.uniform(0.03, 0.5, m)
    rho = rng.uniform(0.6, 0.995, m)
    rare = rng.random(m) < 0.08                                     # rare variants, drawn afresh
    f[rare] = rng.uniform(0.004, 0.045, rare.sum()); rho[rare] = 0.0
    h = np.zeros((2 * N, m), dtype=np.int8)
    h[:, 0] = rng.random(2 * N) < f[0]
    for j in range(1, m):
        copy = rng.random(2 * N) < rho[j]
        fresh = rng.random(2 * N) < f[j]
        h[:, j] = np.where(copy, h[:, j - 1], fresh)
        if rng.random() < 0.3: h[:, j] = 1 - h[:, j]                # the counted allele changes
    G = (h[:N] + h[N:]).T.astype(np.int64)                          # variants x individuals
    G[rng.random(G.shape) < 0.004] = -1                             # missing calls
    for j in rng.choice(m, 5, replace=False): G[j, :] = rng.choice([0, 2])      # monomorphic
    j = int(rng.integers(m)); G[j, :] = 1                           # every individual heterozygous
    j = int(rng.integers(m)); G[j, : N // 2] = -1                   # half of the calls missing
    bp = np.cumsum(rng.integers(150, 6000, m)) + 100000
    cm = np.round(np.cumsum(rng.uniform(0.0002, 0.012, m)), 6)
    a1 = rng.integers(0, 4, m)
    other = np.array([[1, 2], [0, 3], [0, 3], [1, 2]])                             # the two bases that are not the complement
    a2 = other[a1, rng.integers(0, 2, m)]
    amb = rng.random(m) < 0.03; a2 = np.where(amb, 3 - a1, a2)                    # a few strand-ambiguous pairs (A/T, C/G)
    snp = [f"rs{chrom}{j:05d}" for j in range(m)]
    p = os.path.join(out, f"panel.{chrom}")
    write_bed(p + ".bed", G)
    with open(p + ".bim", "w") as fh:
        for j in range(m): fh.write(f"{chrom}\t{snp[j]}\t{cm[j]}\t{bp[j]}\t{BASES[a1[j]]}\t{BASES[a2[j]]}\n")
    with open(p + ".fam", "w") as fh:
        for i in range(N): fh.write(f"F{i:03d} I{i:03d} 0 0 {1 + i % 2} -9\n")
    with open(p + ".frq", "w") as fh:                               # as plink --freq writes it
        fh.write(" CHR         SNP   A1   A2          MAF  NCHROBS\n")
        for j in range(m):
            g = G[j][G[j] >= 0]; frq = g.sum() / (2 * len(g)) if len(g) else 0
            fh.write(f"{chrom:4d} {snp[j]:>11s} {BASES[a1[j]]:>4s} {BASES[a2[j]]:>4s} {min(frq, 1 - frq):12.4g} {2 * len(g):8d}\n")
    # annotations: everything, a block, scattered, and a continuous one
    A = np.zeros((m, 4))
    A[:, 0] = 1
    A[m // 5: m // 2, 1] = 1
    A[rng.random(m) < 0.25, 2] = 1
    A[:, 3] = np.round(rng.gamma(2.0, 0.5, m), 3) * (rng.random(m) < 0.6)
    names = ["base", "block", "scattered", "weight"]
    with gzip.open(os.path.join(out, f"annot.{chrom}.annot.gz"), "wt") as fh:
        fh.write("CHR\tBP\tSNP\tCM\t" + "\t".join(names) + "\n")
        for j in range(m): fh.write(f"{chrom}\t{bp[j]}\t{snp[j]}\t{cm[j]}\t" + "\t".join(f"{x:g}" for x in A[j]) + "\n")
    with open(os.path.join(out, f"thin.{chrom}.annot"), "w") as fh:
        fh.write("\t".join(names[:3]) + "\n")
        for j in range(m): fh.write("\t".join(f"{x:g}" for x in A[j, :3]) + "\n")
    # two cell-type annotations for --h2-cts, each in its own file
    for k in range(2):
        c = (rng.random(m) < 0.15 + 0.1 * k).astype(int)
        with gzip.open(os.path.join(out, f"cell{k}.{chrom}.annot.gz"), "wt") as fh:
            fh.write("CHR\tBP\tSNP\tCM\tcell\n")
            for j in range(m): fh.write(f"{chrom}\t{bp[j]}\t{snp[j]}\t{cm[j]}\t{c[j]}\n")
    with open(os.path.join(out, f"cont.{chrom}.cts"), "w") as fh:
        v = np.round(rng.normal(0, 1, m), 4)
        for j in range(m): fh.write(f"{snp[j]}\t{v[j]}\n")
    with open(os.path.join(out, f"cont2.{chrom}.cts"), "w") as fh:
        v = np.round(rng.uniform(0, 10, m), 3)
        for j in range(m): fh.write(f"{snp[j]}\t{v[j]}\n")
    with open(os.path.join(out, f"extract.{chrom}.txt"), "w") as fh:
        for j in np.sort(rng.choice(m, m * 2 // 3, replace=False)): fh.write(snp[j] + "\n")
    with open(os.path.join(out, f"print.{chrom}.txt"), "w") as fh:
        for j in np.sort(rng.choice(m, m // 3, replace=False)): fh.write(snp[j] + "\n")
rng = np.random.default_rng(7)
with open(os.path.join(out, "keep.txt"), "w") as fh:
    for i in np.sort(rng.choice(N, 90, replace=False)): fh.write(f"I{i:03d}\n")
print("panel written to", out)
