#!/bin/bash
# Download the public inputs of the validation campaign (docs/VALIDATION.md, "The public
# campaign"):
#   1000 Genomes, 30x high-coverage phased panel on GRCh38 (3,202 samples), one VCF per
#   chromosome, and the table that says which population every sample belongs to
#   four GWAS of the GWAS Catalog, harmonised tables: LDL cholesterol (GCST90239658),
#   triglycerides (GCST90239664), total cholesterol (GCST90239676) and coronary artery
#   disease (GCST90132314)
# About 35 GB: the 22 VCFs 29.8 GB and the four tables 5.5 GB (sizes as the servers
# reported them on 4 December 2026).
#
# Usage: 01_download.sh <data dir> [parallel downloads, default 3]
# Writes <data dir>/1000g/ and <data dir>/gwas/; the next step is 02_build_panel.sh.
#
# Written from the download commands recorded by the campaign (https, since ftp is blocked
# on some networks). Checked when it was written: a HEAD request to each of the 22 VCFs, the
# sample table and the four GWAS tables answers with a size. NOT re-run: the download itself.
set -euo pipefail
T=${1:?usage: 01_download.sh <data dir> [parallel downloads]}; J=${2:-3}
mkdir -p "$T/1000g" "$T/gwas"
KG=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage
GW=https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
{
  echo "$KG/20130606_g1k_3202_samples_ped_population.txt $T/1000g/samples_population.txt"
  for c in $(seq 1 22); do
    f=1kGP_high_coverage_Illumina.chr$c.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
    echo "$KG/working/20220422_3202_phased_SNV_INDEL_SV/$f $T/1000g/$f"
  done
  for g in GCST90239001-GCST90240000/GCST90239658 GCST90239001-GCST90240000/GCST90239664 \
           GCST90239001-GCST90240000/GCST90239676 GCST90132001-GCST90133000/GCST90132314; do
    id=${g#*/}
    echo "$GW/$g/harmonised/$id.h.tsv.gz $T/gwas/$id.h.tsv.gz"
  done
} > "$T/download_list.txt"
# One file: skip it if it has the size the server reports, else resume it.
fetch () {
  local url=$1 out=$2 want have
  want=$(curl -sIL --max-time 60 "$url" | tr -d '\r' | awk 'tolower($1) == "content-length:" {n = $2} END {print n}')
  have=$(stat -c %s "$out" 2>/dev/null || echo 0)
  if [ -n "$want" ] && [ "$want" = "$have" ]; then return 0; fi
  if [ -n "$want" ] && [ "$have" -gt "$want" ]; then echo "TOO LARGE (delete and rerun): $out"; return 1; fi
  curl -sSL --retry 8 --retry-delay 20 -C - -o "$out" "$url" || { echo "FAILED $url"; return 1; }
}
export -f fetch
# servers refuse a connection now and then: up to five passes over whatever is incomplete
for pass in 1 2 3 4 5; do
  xargs -P "$J" -n 2 bash -c 'fetch "$0" "$1"' < "$T/download_list.txt" > "$T/download_pass$pass.log" 2>&1 || true
  if ! grep -q -E "FAILED|TOO LARGE" "$T/download_pass$pass.log"; then break; fi
  sleep 60
done
if grep -q -E "FAILED|TOO LARGE" "$T/download_pass$pass.log"; then echo "INCOMPLETE, see $T/download_pass$pass.log"; exit 1; fi
# the compressed files must decompress
for f in "$T"/1000g/*.vcf.gz "$T"/gwas/*.h.tsv.gz; do
  gzip -t "$f" 2>/dev/null || { echo "DAMAGED $f (delete it and rerun)"; exit 1; }
done
echo "downloads complete: $(ls "$T/1000g" | wc -l) files in 1000g, $(ls "$T/gwas" | wc -l) in gwas"
