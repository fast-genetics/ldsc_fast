#!/bin/bash
# ldsc_fast: time and memory as the problem grows, chromosome 22, one run at a time.
#  A people:      the whole 1000 Genomes panel, the first n people of the .fam (--keep): pip original, ldsc_fast on 1 and on 4 threads
#  B window:      the European panel, --ld-wind-kb 250 .. 5000: pip original, ldsc_fast on 1 thread
#  C annotations: the European panel, k binary annotation columns (seeded random, 10% of SNPs each; column 1 all SNPs): pip, ldsc_fast 1 thread
# Usage: scaling.sh ALL_CHR22_PREFIX EUR_CHR22_PREFIX RESULTS_DIR   (LDSC_FAST, LDSC_SIF, LDSC_BIND from the environment)
# Results: RESULTS_DIR/usage.tsv (labels kind_series_value), compare.txt.
V=$(cd "$(dirname "$0")/.." && pwd); P=${LDSC_FAST:-ldsc_fast}; S=${LDSC_SIF:?the image of the original, built from container/original (LDSC_SIF)}
ALL=${1:?PLINK prefix of chromosome 22, whole 1000 Genomes panel}; EUR=${2:?PLINK prefix of chromosome 22, European panel}; W=${3:?results directory}; mkdir -p $W/in $W/out; cd $W
pip () { python3 $V/sampled.py $W/usage.tsv pip_$1 1 apptainer exec ${LDSC_BIND:+--bind $LDSC_BIND} --env OPENBLAS_NUM_THREADS=1 --env OMP_NUM_THREADS=1 $S ldsc-pip "${@:2}" --out out/pip_$1 > /dev/null 2>&1; }
fast () { RAYON_NUM_THREADS=$2 python3 $V/sampled.py $W/usage.tsv fast$2_$1 1 $P "${@:3}" --out out/fast$2_$1 > /dev/null 2>&1; }
same () { echo "$1: $(cmp -s <(zcat out/pip_$1.l2.ldscore.gz) <(zcat out/fast1_$1.l2.ldscore.gz) && echo identical || echo DIFFERENT) $(zcat out/pip_$1.l2.ldscore.gz | tail -n +2 | wc -l) SNPs" >> compare.txt; }
for n in 250 500 1000 2000 3202; do
  head -$n $ALL.fam | awk '{print $2}' > in/keep_$n.txt
  A="--bfile $ALL --keep in/keep_$n.txt --l2 --ld-wind-kb 1000 --maf 0.01"
  pip people_$n $A; fast people_$n 1 $A; fast people_$n 4 $A; same people_$n
done
echo "=== A_DONE $(date -u +%FT%T)" >> compare.txt
for w in 250 500 1000 2000 5000; do
  A="--bfile $EUR --l2 --ld-wind-kb $w --maf 0.01"
  pip window_$w $A; fast window_$w 1 $A; same window_$w
done
echo "=== B_DONE $(date -u +%FT%T)" >> compare.txt
for k in 1 10 50 97; do
  python3 - $EUR.bim in/annot_$k.annot.gz $k <<'PY'
import sys, gzip, random
bim, out, k = sys.argv[1], sys.argv[2], int(sys.argv[3])
random.seed(22)
n = sum(1 for _ in open(bim))
with gzip.open(out, "wt", compresslevel=1) as f:
    f.write("\t".join(["base"] + [f"a{j}" for j in range(1, k)]) + "\n")
    for _ in range(n): f.write("\t".join(["1"] + ["1" if random.random() < 0.1 else "0" for _ in range(1, k)]) + "\n")
PY
  A="--bfile $EUR --l2 --ld-wind-kb 1000 --maf 0.01 --thin-annot --annot in/annot_$k.annot.gz"
  pip annot_$k $A; fast annot_$k 1 $A; same annot_$k
done
echo "=== SCALE_DONE $(date -u +%FT%T)" >> compare.txt
