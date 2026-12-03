#!/bin/bash
# A runnable example on the synthetic panel of the bundled answer key: LD scores of one
# chromosome, munging of a GWAS table, heritability and genetic correlation. The results are
# compared with examples/expected (the output of the original).
#   examples/run.sh [path/to/ldsc_fast]
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); B=${1:-$HERE/../bin/ldsc_fast}; B=$(cd "$(dirname "$B")" && pwd)/$(basename "$B")
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
cp -r "$HERE/../tests/golden/data" "$W/data"; mkdir "$W/out"; cd "$W"
for c in 1 2 3; do
  "$B" --exact --bfile data/panel.$c --l2 --ld-wind-cm 1 --out out/base.$c > /dev/null
  "$B" --exact --bfile data/panel.$c --l2 --ld-wind-cm 1 --extract data/extract.$c.txt --out out/w.$c > /dev/null
done
"$B" munge-sumstats --exact --sumstats data/ss/A.raw.txt --out out/A > /dev/null
"$B" --exact --h2 out/A.sumstats.gz --ref-ld-chr out/base. --w-ld-chr out/w. --out out/A_h2 > /dev/null
"$B" --exact --rg data/ss/A.sumstats.gz,data/ss/B.sumstats.gz --ref-ld-chr out/base. --w-ld-chr out/w. --out out/A_B > /dev/null
n=0
for f in base.3.l2.ldscore.gz A.sumstats.gz A_h2.log A_B.log; do
  if [[ $f == *.gz ]]; then gzip -cd out/$f > out/x; else grep -v "^Beginning analysis at \|^Analysis finished at \|^Total time elapsed: " out/$f > out/x; fi
  cmp -s out/x "$HERE/expected/${f%.gz}" || { echo "DIFFERENT: $f"; exit 1; }
  n=$((n + 1))
done
echo "the example gives the expected output ($n files)"
sed -n '/^Total Observed/,/^Ratio\|^Intercept/p' out/A_h2.log
