#!/bin/bash
# The public campaign of docs/VALIDATION.md: the original, `ldsc_fast --exact` and `ldsc_fast`
# on the same inputs, and the comparison of every file they write (compare_dirs.py).
#
#   run_campaign.sh <data dir> <ldsc_fast> <original image> <result dir>
#
#   <data dir>        panel_chr<N>.{bed,bim,fam} (02_build_panel.sh) and gwas/<accession>.h.tsv.gz
#                     (01_download.sh)
#   <ldsc_fast>       the binary: a release, or target/release/ldsc_fast
#   <original image>  the Apptainer image of the original, built without root:
#                       apptainer build ldsc_original.sif container/original/ldsc_original.def
#   <result dir>      everything the runs write; the comparison of a part is <result dir>/<part>/compare.txt
#
# Parts, run in this order (all but py2 by default; PARTS="l2 reg" for some of them, PARTS="py2"
# to add the last); a later part reads what an earlier one wrote:
#   prep    gwas_prep.py: the regression SNPs and the four GWAS tables, named as the panel names SNPs
#   l2      LD scores of the 22 autosomes: the original, ldsc_fast --exact, ldsc_fast
#   reg     reference and weight LD scores of the regression SNPs (computed once, by ldsc_fast,
#           and read by all programs); munging of the four GWAS; --h2 of each trait in four
#           variants; --rg of the four traits in five calls
#   part    make_annot of two BED files (windows around lead variants of the LDL and CAD
#           GWAS), LD scores with three annotations, --h2 --overlap-annot, --h2-cts
#   tinyp   p-values below the smallest double: the original with the same two rules added
#           (patch_tiny_p.py) against ldsc_fast: munging and --rg
#   pip     the pip installation of the original (numpy and scipy on OpenBLAS) on the parts
#           above, compared with the reference installation
#   py2     bulik/ldsc 1.0.1 on Python 2.7 (needs PY2_IMAGE, built from container/original/ldsc_py2.def)
#
# Environment: PARTS; CHROMS (default 1..22); ANNOT_CHROMS (default "20 21 22", the
# chromosomes on which the original runs the annotated LD scores and make_annot); JOBS
# (default 1): LD score runs of different chromosomes at a time (up to 1 GB each);
# THREADS (default 1): threads of ldsc_fast, the files do not depend on it; MUNGE_N
# (default 1165690): the --N passed to every munging call, as in the validated runs (the
# four tables have an N column, which munge_sumstats.py then uses); LOCI (a URL, default the
# list of windows of the coloc_fast validation, pinned to a commit). Needs apptainer, python3,
# curl, awk, zcat, gzip. The original (reference installation) needs about 5 hours of CPU time
# on the machine of docs/BENCHMARKS.md, nearly all of it for the LD scores; the part pip
# adds about an hour.
#
# The options and the order of the calls are those of the campaign, and every program gets
# the same arguments (the "Call:" line of a log must agree). When this script was written, all
# parts were run once, as a check of the plumbing, on the synthetic panel of tests/golden
# (chromosomes 1 to 3, with campaign-style variant ids) and invented GWAS tables, with
# ldsc_fast 0.1.1 and the original's image. It was NOT run on the public data: the 1000
# Genomes panel and the four GWAS tables were not downloaded for this.
set -uo pipefail
[ $# -eq 4 ] || { echo "usage: run_campaign.sh <data dir> <ldsc_fast> <original image> <result dir>" >&2; exit 2; }
D=$(cd "$1" && pwd) || exit 1
P=$(readlink -f "$2"); S=$(readlink -f "$3")
mkdir -p "$4" && R=$(cd "$4" && pwd)
V=$(cd "$(dirname "$0")" && pwd)
PARTS=${PARTS:-"prep l2 reg part tinyp pip"}
CHROMS=${CHROMS:-$(seq 1 22 | tr '\n' ' ')}
ANNOT_CHROMS=${ANNOT_CHROMS:-"20 21 22"}
JOBS=${JOBS:-1}; THREADS=${THREADS:-1}; MUNGE_N=${MUNGE_N:-1165690}
ACC="GCST90239658 GCST90239664 GCST90239676 GCST90132314"    # LDL, triglycerides, total cholesterol, CAD
# the loci that the windows of the annotations come from: the list of the coloc_fast validation
LOCI=${LOCI:-https://raw.githubusercontent.com/fast-genetics/coloc_fast/4f62078fd5c0d28e7e539d221ae70c6da915125e/validation/public/loci.tsv}
BIND=$(printf '%s\n' "$D" "$R" "$V" | sort -u | paste -sd, -)
REG=$R/reg; PART=$R/part
L2="--l2 --ld-wind-kb 1000 --maf 0.01"
H2_VARIANTS=("|" "_int|--intercept-h2 1" "_notwo|--two-step 1000000" "_liab|--samp-prev 0.1 --pop-prev 0.05")
mkdir -p "$R/logs"

# ---- the programs: one function, so that every program is called with the same arguments
orig ()    { apptainer exec --bind "$BIND" "$S" "$@"; }
origpip () { apptainer exec --bind "$BIND" --env OPENBLAS_NUM_THREADS=1 --env OMP_NUM_THREADS=1 "$S" "$@"; }
origpy2 () { apptainer exec --bind "$BIND" "${PY2_IMAGE:-none}" "$@"; }
port ()    { RAYON_NUM_THREADS=$THREADS "$P" "$@"; }
# prog <orig|exact|default|pip|py2> <ldsc|munge|annot> arguments...
prog () {
  local k=$1 p=$2; shift 2
  case $k:$p in
    orig:ldsc)    orig ldsc "$@" ;;          orig:munge)    orig munge_sumstats "$@" ;;
    orig:annot)   orig make_annot "$@" ;;
    pip:ldsc)     origpip ldsc-pip "$@" ;;   pip:munge)     origpip munge_sumstats-pip "$@" ;;
    py2:ldsc)     origpy2 ldsc "$@" ;;       py2:munge)     origpy2 munge_sumstats "$@" ;;
    exact:ldsc)   port --exact "$@" ;;       exact:munge)   port munge-sumstats --exact "$@" ;;
    default:ldsc) port "$@" ;;               default:munge) port munge-sumstats "$@" ;;
    exact:annot|default:annot) port make-annot "$@" ;;
    *) echo "no program $k:$p" >&2; return 2 ;;
  esac
}
# run <label> command...: the output goes to logs/<label>.txt; a call that fails is recorded
# and the campaign goes on (the script returns failure at the end)
run () {
  local label=$1; shift
  "$@" > "$R/logs/$label.txt" 2>&1; local st=$?
  printf '%s\t%s\n' "$label" "$st" >> "$R/logs/status.tsv"
  if [ $st -ne 0 ] && [[ $label != py2_* ]]; then echo "FAILED $label (exit status $st, see logs/$label.txt)" | tee -a "$R/failed.txt" >&2; fi
  return 0
}
# at most JOBS calls at a time
par () { while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do wait -n; done; "$@" & }
# compare <part> <original dir> <exact dir> <default dir> [...]: compare_dirs.py on triples of directories
compare () {
  local part=$1; shift
  mkdir -p "$R/$part"
  python3 "$V/compare_dirs.py" "$@" 2>&1 | tee "$R/$part/compare.txt"
}
label_of () { local l=${1#"$R"/}; echo "${l//\//_}"; }

# ---- the calls
l2_calls () {      # <kind> <out dir> [more options]: LD scores of every chromosome
  local k=$1 o=$2 c; shift 2
  mkdir -p "$o"
  for c in $CHROMS; do par run "$(label_of "$o")_chr$c" prog "$k" ldsc --bfile "$D/panel_chr$c" $L2 "$@" --out "$o/chr$c"; done
  wait
}
munge_calls () {   # <kind>
  local k=$1 a
  mkdir -p "$REG/munge_$k"
  for a in $ACC; do run "munge_${k}_$a" prog "$k" munge --sumstats "$REG/in/$a.raw.tsv.gz" --N "$MUNGE_N" --out "$REG/munge_$k/$a"; done
}
h2_calls () {      # <kind>: four traits in four variants, from the files the original munged
  local k=$1 a v tag opt
  mkdir -p "$REG/h2_$k"
  for a in $ACC; do for v in "${H2_VARIANTS[@]}"; do
    tag=${v%%|*}; opt=${v#*|}
    run "h2_${k}_$a$tag" prog "$k" ldsc --h2 "$REG/munge_orig/$a.sumstats.gz" --ref-ld-chr "$REG/ref/chr" --w-ld-chr "$REG/w/chr" $opt --print-delete-vals --print-cov --out "$REG/h2_$k/$a$tag"
  done; done
}
rg_calls () {      # <kind>: the four traits in five calls
  local k=$1 a L="" L2r="" v tag opt
  for a in $ACC; do L+="$REG/munge_orig/$a.sumstats.gz,"; done; L=${L%,}
  for a in $(echo $ACC | tr ' ' '\n' | tac); do L2r+="$REG/munge_orig/$a.sumstats.gz,"; done; L2r=${L2r%,}
  mkdir -p "$REG/rg_$k"
  for v in "all|--rg $L" "rev|--rg $L2r" "two|--rg $L --two-step 30" \
           "int|--rg $L --intercept-h2 1,1,1,1 --intercept-gencov 0,0,0,0" "print|--rg $L --print-delete-vals --print-cov"; do
    tag=${v%%|*}; opt=${v#*|}
    run "rg_${k}_$tag" prog "$k" ldsc $opt --ref-ld-chr "$REG/ref/chr" --w-ld-chr "$REG/w/chr" --out "$REG/rg_$k/$tag"
  done
}
annot_l2_calls () { # <kind> <out dir>: LD scores with the three annotations on ANNOT_CHROMS
  local k=$1 o=$2 c; shift 2
  mkdir -p "$o"
  for c in $ANNOT_CHROMS; do par run "$(label_of "$o")_chr$c" prog "$k" ldsc --bfile "$D/panel_chr$c" $L2 --thin-annot --print-snps "$REG/in/regression.$c.snplist" --annot "$PART/ld/chr$c.annot.gz" --out "$o/chr$c"; done
  wait
}
part_h2_calls () {  # <kind>: partitioned heritability, overlapping annotations
  local k=$1 a
  mkdir -p "$PART/h2_$k"
  for a in $ACC; do run "part_h2_${k}_$a" prog "$k" ldsc --h2 "$REG/munge_orig/$a.sumstats.gz" --ref-ld-chr "$PART/ld/chr" --w-ld-chr "$REG/w/chr" --overlap-annot --not-M-5-50 --print-coefficients --out "$PART/h2_$k/$a"; done
}
# the original with the lines that the default mode corrects changed (the same copy that
# validation/golden/make_golden.py makes): the two p-value rules, and --h2-cts
make_patched () {
  [ -d "$R/ldsc_patched" ] && return 0
  orig /opt/ref/bin/python "$V/patch_tiny_p.py" /opt/ldsc "$R/ldsc_patched" > "$R/logs/patch.txt" 2>&1 || { echo "FAILED patch_tiny_p.py, see logs/patch.txt" >&2; return 1; }
  orig /opt/ref/bin/python - "$R/ldsc_patched/ldscore/sumstats.py" >> "$R/logs/patch.txt" 2>&1 <<'EOF'
import sys
p = sys.argv[1]; t = open(p).read()
old = "how='left').loc[:,1:])"
assert t.count(old) == 1, old
open(p, "w").write(t.replace(old, "how='left').iloc[:,1:])"))
EOF
}

# ---- the parts
part_prep () {
  mkdir -p "$REG/in"
  local t=() a
  for a in $ACC; do t+=("$D/gwas/$a.h.tsv.gz"); done
  python3 "$V/gwas_prep.py" "$D/panel_chr{chr}" "$REG/in" "${t[@]}" 2>&1 | tee "$REG/prep.log"
}
part_l2 () {
  local k
  for k in orig exact default; do l2_calls "$k" "$R/l2/$k"; done
  compare l2 "$R/l2/orig" "$R/l2/exact" "$R/l2/default"
}
part_reg () {
  local k c
  mkdir -p "$REG/ref" "$REG/w"
  for c in $CHROMS; do
    [ -s "$REG/ref/chr$c.l2.ldscore.gz" ] || par run "ref_chr$c" prog default ldsc --bfile "$D/panel_chr$c" $L2 --print-snps "$REG/in/regression.$c.snplist" --out "$REG/ref/chr$c"
    [ -s "$REG/w/chr$c.l2.ldscore.gz" ] || par run "w_chr$c" prog default ldsc --bfile "$D/panel_chr$c" $L2 --extract "$REG/in/regression.$c.snplist" --out "$REG/w/chr$c"
  done
  wait
  for k in orig exact default; do munge_calls $k; done
  for k in orig exact default; do h2_calls $k; done
  for k in orig exact default; do rg_calls $k; done
  compare reg --corrected-default "$REG/munge_default" --corrected-default "$REG/rg_default" \
              "$REG/munge_orig" "$REG/munge_exact" "$REG/munge_default" \
              "$REG/h2_orig" "$REG/h2_exact" "$REG/h2_default" \
              "$REG/rg_orig" "$REG/rg_exact" "$REG/rg_default"
}
part_part () {
  local a c k
  make_patched || return 1
  mkdir -p "$PART/bed" "$PART/annot_orig" "$PART/annot_port" "$PART/ld" "$PART/ldl" "$PART/cad"
  # two BED files: the windows of the LDL and of the CAD loci of the coloc_fast validation
  curl -sSL --retry 5 -o "$PART/loci.tsv" "$LOCI" || { echo "FAILED to download $LOCI" >&2; return 1; }
  awk -F'\t' 'NR > 1 && $1 ~ /GCST90239658/ {print "chr" $2 "\t" $3 "\t" $4}' "$PART/loci.tsv" > "$PART/bed/ldl.bed"
  awk -F'\t' 'NR > 1 && $1 ~ /GCST90132314/ {print "chr" $2 "\t" $3 "\t" $4}' "$PART/loci.tsv" > "$PART/bed/cad.bed"
  # make_annot.py: its files are longer than the panel where SNPs share a position (LDSC_NOTES.md)
  for c in $ANNOT_CHROMS; do for a in ldl cad; do
    run "annot_orig_${a}_$c" prog orig annot --bed-file "$PART/bed/$a.bed" --bimfile "$D/panel_chr$c.bim" --annot-file "$PART/annot_orig/$a.$c.annot.gz"
    run "annot_port_${a}_$c" prog default annot --bed-file "$PART/bed/$a.bed" --bimfile "$D/panel_chr$c.bim" --annot-file "$PART/annot_port/$a.$c.annot.gz"
  done; done
  # the annotation files of the next steps: one row per SNP of the panel (1 if the SNP is
  # inside a window); three columns (all SNPs, LDL windows, CAD windows), and each set alone
  for c in $CHROMS; do
    for a in ldl cad; do
      awk -v c="chr$c" 'NR == FNR { if ($1 == c) { s[n] = $2; e[n] = $3; n++ } next }
                        { v = 0; for (i = 0; i < n; i++) if ($4 > s[i] && $4 <= e[i]) { v = 1; break } print v }' \
          "$PART/bed/$a.bed" "$D/panel_chr$c.bim" > "$PART/$a.$c.col"
    done
    { printf 'base\tldl\tcad\n'; paste <(awk '{print 1}' "$PART/ldl.$c.col") "$PART/ldl.$c.col" "$PART/cad.$c.col"; } | gzip > "$PART/ld/chr$c.annot.gz"
    { echo ldl; cat "$PART/ldl.$c.col"; } | gzip > "$PART/ldl/chr$c.annot.gz"
    { echo cad; cat "$PART/cad.$c.col"; } | gzip > "$PART/cad/chr$c.annot.gz"
    for a in ld ldl cad; do
      par run "annot_ld_${a}_chr$c" prog default ldsc --bfile "$D/panel_chr$c" $L2 --thin-annot --print-snps "$REG/in/regression.$c.snplist" --annot "$PART/$a/chr$c.annot.gz" --out "$PART/$a/chr$c"
    done
  done
  wait
  for k in orig exact default; do annot_l2_calls $k "$PART/l2_$k"; done
  for k in orig exact default; do part_h2_calls $k; done
  # --h2-cts: the original stops (a TypeError), so it is the copy with its line corrected
  printf 'ldl_windows\t%s\ncad_windows\t%s\nboth\t%s,%s\n' "$PART/ldl/chr" "$PART/cad/chr" "$PART/ldl/chr" "$PART/cad/chr" > "$PART/cell.ldcts"
  mkdir -p "$PART/cts_orig" "$PART/cts_default"
  for a in GCST90239658 GCST90132314; do
    local C=(--h2-cts "$REG/munge_orig/$a.sumstats.gz" --ref-ld-chr "$REG/ref/chr" --w-ld-chr "$REG/w/chr" --ref-ld-chr-cts "$PART/cell.ldcts" --print-all-cts)
    run "cts_orig_$a" orig /opt/ref/bin/python "$R/ldsc_patched/ldsc.py" "${C[@]}" --out "$PART/cts_orig/$a"
    run "cts_default_$a" port "${C[@]}" --out "$PART/cts_default/$a"
  done
  compare part "$PART/annot_orig" "$PART/annot_port" "$PART/annot_port" \
               "$PART/l2_orig" "$PART/l2_exact" "$PART/l2_default" \
               "$PART/h2_orig" "$PART/h2_exact" "$PART/h2_default" \
               "$PART/cts_orig" "$PART/cts_default" "$PART/cts_default"
}
part_tinyp () {
  local W=$R/tinyp a L=""
  make_patched || return 1
  mkdir -p "$W/munge_fixed" "$W/rg_fixed" "$W/rg_default"
  for a in $ACC; do
    run "tinyp_munge_$a" orig /opt/ref/bin/python "$R/ldsc_patched/munge_sumstats.py" --sumstats "$REG/in/$a.raw.tsv.gz" --N "$MUNGE_N" --out "$W/munge_fixed/$a"
    L+="$W/munge_fixed/$a.sumstats.gz,"
  done
  L=${L%,}
  run tinyp_rg_fixed orig /opt/ref/bin/python "$R/ldsc_patched/ldsc.py" --rg "$L" --ref-ld-chr "$REG/ref/chr" --w-ld-chr "$REG/w/chr" --out "$W/rg_fixed/all"
  run tinyp_rg_default port --rg "$L" --ref-ld-chr "$REG/ref/chr" --w-ld-chr "$REG/w/chr" --out "$W/rg_default/all"
  # exact mode against the unchanged original; default mode against the original with the same rules
  compare tinyp "$REG/munge_orig" "$REG/munge_exact" "$REG/munge_exact" \
                "$W/munge_fixed" "$REG/munge_default" "$REG/munge_default" \
                "$W/rg_fixed" "$W/rg_default" "$W/rg_default"
}
part_pip () {
  l2_calls pip "$R/l2/pip"
  annot_l2_calls pip "$PART/l2_pip"
  munge_calls pip; h2_calls pip; rg_calls pip; part_h2_calls pip
  compare pip --pip "$R/l2/orig" "$R/l2/pip" "$R/l2/pip" "$PART/l2_orig" "$PART/l2_pip" "$PART/l2_pip" \
              "$REG/munge_orig" "$REG/munge_pip" "$REG/munge_pip" "$REG/h2_orig" "$REG/h2_pip" "$REG/h2_pip" \
              "$REG/rg_orig" "$REG/rg_pip" "$REG/rg_pip" "$PART/h2_orig" "$PART/h2_pip" "$PART/h2_pip"
}
part_py2 () {
  local a L="" c
  [ -f "${PY2_IMAGE:-}" ] || { echo "py2: set PY2_IMAGE to the image built from container/original/ldsc_py2.def" >&2; return 1; }
  mkdir -p "$R/l2/py2" "$REG/munge_py2" "$REG/h2_py2" "$REG/rg_py2"
  for c in 22; do case " $CHROMS " in *" $c "*) run "py2_l2_chr$c" prog py2 ldsc --bfile "$D/panel_chr$c" $L2 --out "$R/l2/py2/chr$c" ;; esac; done
  for a in $ACC; do
    run "py2_munge_$a" prog py2 munge --sumstats "$REG/in/$a.raw.tsv.gz" --N "$MUNGE_N" --out "$REG/munge_py2/$a"
    run "py2_h2_$a" prog py2 ldsc --h2 "$REG/munge_orig/$a.sumstats.gz" --ref-ld-chr "$REG/ref/chr" --w-ld-chr "$REG/w/chr" --print-delete-vals --print-cov --out "$REG/h2_py2/$a"
    L+="$REG/munge_orig/$a.sumstats.gz,"
  done
  run py2_rg prog py2 ldsc --rg "${L%,}" --ref-ld-chr "$REG/ref/chr" --w-ld-chr "$REG/w/chr" --print-delete-vals --out "$REG/rg_py2/all"
  echo "py2: outputs are in l2/py2, reg/munge_py2, reg/h2_py2 and reg/rg_py2; it is a comparison only (docs/VALIDATION.md says what differs), logs/status.tsv has the exit statuses"
}

status=0
before=0
if [ -f "$R/failed.txt" ]; then before=$(wc -l < "$R/failed.txt"); fi
for part in $PARTS; do
  echo "=== $part $(date -u +%FT%TZ)"
  case $part in
    prep|l2|reg|part|tinyp|pip|py2) "part_$part" || status=1 ;;
    *) echo "unknown part $part" >&2; exit 2 ;;
  esac
done
failed=0
if [ -f "$R/failed.txt" ]; then failed=$(( $(wc -l < "$R/failed.txt") - before )); fi
echo "=== done $(date -u +%FT%TZ): $failed failed calls (failed.txt), exit statuses in logs/status.tsv"
if [ "$failed" -gt 0 ]; then status=1; fi
exit "$status"
