#!/bin/bash
# The reference panel of the campaign: the 633 European samples of the 1000 Genomes 30x
# panel (GRCh38) as one PLINK 1 fileset per chromosome, panel_chr<N>.{bed,bim,fam}. Biallelic
# SNVs and indels (alleles up to 50 bp), variant ids chr<N>:<position>:<ref>:<alt>, minor
# allele frequency of at least 0.5 % among the founders of the set. The files have no genetic
# map, so the LD scores of the campaign use windows in kb (--ld-wind-kb 1000). The LD score
# runs then keep the SNPs with --maf 0.01: 11,344,198 SNPs on the 22 chromosomes.
#
# Usage: 02_build_panel.sh <data dir> [threads, default 4] [chromosome ...]
#   <data dir> is the one 01_download.sh filled; without chromosomes all 22 are built, one
#   after the other. Needs plink2 on the PATH (or PLINK2=/path/to/plink2); the conversion to
#   PLINK 1 files of the campaign was done with PLINK v2.0.0-b.1.4.
#
# These are the commands with which the panel of the campaign was made (the same as the
# panel scripts of the susie_fast and cojo_fast repositories, restricted to the European
# samples). NOT re-run when this script was written.
set -euo pipefail
T=${1:?usage: 02_build_panel.sh <data dir> [threads] [chromosome ...]}; TH=${2:-4}; shift $(( $# < 2 ? $# : 2 ))
CHRS=${*:-$(seq 1 22)}
P=${PLINK2:-plink2}
mkdir -p "$T/1000g/chr"
cd "$T/1000g"
# parents of every sample (so that plink2 knows the founders), and the European samples
if [ ! -s chr/eur.txt ]; then
  awk 'NR > 1 {print $2 "\t" $3 "\t" $4}' samples_population.txt > chr/parents.txt
  awk 'NR > 1 && $7 == "EUR" {print $2}' samples_population.txt > chr/eur.tmp && mv chr/eur.tmp chr/eur.txt
fi
for c in $CHRS; do
  [ -s "$T/panel_chr$c.bed" ] && { echo "chromosome $c: done already"; continue; }
  $P --vcf 1kGP_high_coverage_Illumina.chr$c.filtered.SNV_INDEL_SV_phased_panel.vcf.gz --keep chr/eur.txt \
     --update-parents chr/parents.txt \
     --max-alleles 2 --set-all-var-ids 'chr@:#:$r:$a' --new-id-max-allele-len 50 missing \
     --make-pgen --out chr/tmp_eur_chr$c --threads "$TH" > /dev/null
  # drop structural variants (symbolic alleles such as <DEL>) and alleles longer than 50 bp
  $P --pfile chr/tmp_eur_chr$c --write-snplist allow-dups --out chr/tmp_eur_chr$c > /dev/null
  awk '$1 == "." || index($1, "<") > 0' chr/tmp_eur_chr$c.snplist | sort -u > chr/drop_eur_chr$c.txt
  $P --pfile chr/tmp_eur_chr$c --exclude chr/drop_eur_chr$c.txt --rm-dup exclude-all --maf 0.005 \
     --make-pgen --out chr/eur_chr$c --threads "$TH" > /dev/null
  $P --pfile chr/eur_chr$c --make-bed --out "$T/panel_chr$c" --threads "$TH" > /dev/null
  echo "chromosome $c: $(wc -l < "$T/panel_chr$c.bim") variants, $(wc -l < "$T/panel_chr$c.fam") samples"
done
