#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
# Part of ldsc_fast (https://github.com/fast-genetics/ldsc_fast). See LICENSE and THIRD_PARTY.md.
"""Expected annotation files for zero-width BED records (start == end), from the original.

Run inside the container of the original (container/original/ldsc_original.def):

    apptainer exec --bind $PWD ldsc_original.sif env PATH=/opt/ref/bin:$PATH \
        /opt/ref/bin/python validation/golden/make_zero_width.py tests/zero_width

It writes `hand.bim`, `rand.bim` and `cases.tsv` into the folder given. Every case is one call of
make_annot.py's own functions (the script is imported, so bedtools is called exactly as the
original calls it: BedTool(file).sort(), .merge() unless --nomerge, then make_annot_files).
Columns of cases.tsv: id, bim, nomerge (0/1), records `chrN:start:end;...` (BED, 0-based),
expected: the ANNOT column as one string of 0 and 1 (one character per row of the output), or
ERR where the original stops. Synthetic data only. Pinned original: bedtools 2.31.1.
"""
import argparse
import os
import random
import sys

sys.path.insert(0, "/opt/ldsc")
import make_annot as MA  # noqa: E402
from pybedtools import BedTool  # noqa: E402

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
work = os.path.join(out, ".work")
os.makedirs(work, exist_ok=True)

# hand.bim: chr1 positions 6..35 and chr2 positions 1..5 (no position on two chromosomes: the
# original joins on the position alone). rand.bim: chr1 positions 1..14.
hand = [("1", "rs1_%d" % p, "0", str(p), "A", "C") for p in range(6, 36)]
hand += [("2", "rs2_%d" % p, "0", str(p), "A", "C") for p in range(1, 6)]
rand_bim = [("1", "rs%d" % p, "0", str(p), "A", "C") for p in range(1, 15)]
for name, rows in (("hand.bim", hand), ("rand.bim", rand_bim)):
    with open(os.path.join(out, name), "w") as f:
        f.write("".join("\t".join(r) + "\n" for r in rows))


def original(bim, recs, nomerge):
    bed = os.path.join(work, "c.txt")
    with open(bed, "w") as f:
        for c, s, e in recs:
            f.write("%s\t%d\t%d\n" % (c, s, e))
    a = argparse.Namespace(bimfile=os.path.join(out, bim), annot_file=os.path.join(work, "o.annot"))
    try:
        b = BedTool(bed).sort()
        if not nomerge:
            b = b.merge()
        MA.make_annot_files(a, b)
    except Exception:
        return "ERR"
    return "".join(open(a.annot_file).read().split()[1:])


cases = []
H = [
    ("Z5", [("chr1", 10, 10)], 0), ("Z1", [("chr1", 6, 6)], 0), ("Z_last", [("chr1", 35, 35)], 0),
    ("Z_past_last", [("chr1", 36, 36)], 0), ("Z_chr2_1", [("chr2", 1, 1)], 0), ("Z_chr2_0", [("chr2", 0, 0)], 0),
    ("O_4_5", [("chr1", 9, 10)], 0), ("O_9_12", [("chr1", 14, 17)], 0),
    ("adj_5_5__6_6", [("chr1", 10, 10), ("chr1", 11, 11)], 0),
    ("same_twice", [("chr1", 10, 10), ("chr1", 10, 10)], 0),
    ("apart_by_2", [("chr1", 10, 10), ("chr1", 12, 12)], 0),
    ("touch_end", [("chr1", 10, 13), ("chr1", 13, 13)], 0),
    ("touch_start", [("chr1", 10, 13), ("chr1", 10, 10)], 0),
    ("one_before", [("chr1", 10, 13), ("chr1", 9, 9)], 0),
    ("one_after", [("chr1", 10, 13), ("chr1", 14, 14)], 0),
    ("two_after", [("chr1", 10, 13), ("chr1", 15, 15)], 0),
    ("inside", [("chr1", 8, 17), ("chr1", 12, 12)], 0),
    ("inside_reversed", [("chr1", 12, 12), ("chr1", 8, 17)], 0),
    ("sep", [("chr1", 7, 9), ("chr1", 15, 15)], 0),
    ("two_chr", [("chr1", 12, 12), ("chr2", 3, 3)], 0),
    ("nm_Z", [("chr1", 12, 12)], 1), ("nm_Z_in_O", [("chr1", 8, 17), ("chr1", 12, 12)], 1),
    ("nm_Z_twice", [("chr1", 12, 12), ("chr1", 12, 12)], 1), ("nm_adjacent", [("chr1", 12, 12), ("chr1", 13, 13)], 1),
    ("nm_overlap_O", [("chr1", 8, 17), ("chr1", 10, 13)], 1), ("nm_Z0", [("chr2", 0, 0)], 1),
    ("Z0_with_O", [("chr1", 0, 0), ("chr1", 10, 12)], 0),
    ("Z0_then_O_merge", [("chr1", 0, 0), ("chr1", 0, 3)], 0),
]
for name, recs, nm in H:
    cases.append(("hand_" + name, "hand.bim", nm, recs))

# a zero-width record at 0 that is not the first of its cluster: the pinned bedtools 2.31.1 does not stop
cases.append(("hand_Z0_not_first", "rand.bim", 0, [("chr1", 0, 1), ("chr1", 0, 0), ("chr1", 1, 1), ("chr1", 7, 7)]))

rnd = random.Random(1)
for i in range(1500):
    recs = []
    for _ in range(rnd.randint(1, 4)):
        s = rnd.randint(0, 14)
        recs.append(("chr1", s, s + rnd.choice([0, 0, 1, 2, 3])))
    nm = 1 if rnd.random() < 0.3 else 0
    cases.append(("rand_%04d" % i, "rand.bim", nm, recs))

with open(os.path.join(out, "cases.tsv"), "w") as f:
    for name, bim, nm, recs in cases:
        f.write("%s\t%s\t%d\t%s\t%s\n" % (name, bim, nm, ";".join("%s:%d:%d" % r for r in recs), original(bim, recs, nm)))
n_err = sum(1 for l in open(os.path.join(out, "cases.tsv")) if l.rstrip("\n").endswith("\tERR"))
print("cases:", len(cases), "original stops on:", n_err)
