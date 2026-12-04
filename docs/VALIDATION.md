# Validation of ldsc_fast

The claim: in exact mode (`--exact`) ldsc_fast writes what the original writes, byte for
byte: the result files, the log, standard output, and the exit status where the original
stops. This page says what was compared, on what, with which result, and how to repeat it.
Everything here was run on public or synthetic data.

## Results

| What was compared with the original | How much | Identical | Different |
|---|---:|---:|---:|
| Bundled answer key: `ldsc.py --l2` | 58 calls | 58 | **0** |
| Bundled answer key: `ldsc.py --h2`, `--rg`, `--h2-cts` | 79 calls | 79 | **0** |
| Bundled answer key: `munge_sumstats.py`, `make_annot.py` | 45 calls | 45 | **0** |
| Bundled answer key: corrections of the default mode, against the original with the same lines changed | 14 calls | 14 | **0** |
| Public campaign: LD scores of 22 autosomes (`.l2.ldscore.gz`, `.l2.M`, `.l2.M_5_50`, log) | 88 files, 11,344,198 SNPs | 88 | **0** |
| Public campaign: munging of four GWAS | 8 files | 8 | **0** |
| Public campaign: `--h2` of four traits in four variants | 64 files | 64 | **0** |
| Public campaign: `--rg` of four traits, five calls | 23 files | 23 | **0** |
| Public campaign: `make_annot`, LD scores with annotations, `--h2 --overlap-annot` | 26 files | 26 | **0** |
| Public campaign: `--h2-cts` against the original with its line corrected | 4 files | 4 | **0** |
| Public campaign: munging of four GWAS and `--rg` in the default mode, against the original with the same two rules for small p-values | 9 files | 9 | **0** |

A file of the public campaign is a result file or a log (`.l2.ldscore.gz`, `.l2.M`,
`.l2.M_5_50`, `.sumstats.gz`, `.results`, `.cov`, `.delete`, `.part_delete`,
`.cell_type_results.txt`, `.annot.gz`, `.log`). The counts are those of the released
binary: the LD scores, the regressions and the munging were run again with it after the
last change to the code.

## The original

[CBIIT/ldsc](https://github.com/CBIIT/ldsc), branch `ldsc313`, commit
`128f99674d5cfb13eaaf60bc889362b4d3b585b4` (3 November 2026), with the versions of its
`requirements.txt`: Python 3.13, numpy 2.4.3, pandas 2.3.3, scipy 1.15.0 (and bitarray 2.9.3,
pybedtools with bedtools 2.31.1), on Linux x86-64.

**The reference installation** takes these from conda-forge with the reference (netlib)
BLAS and LAPACK 3.11.0 under numpy and scipy, and switches numpy's AVX-512 code paths off
(`NPY_DISABLE_CPU_FEATURES`), so that `exp`, `log` and `pow` are the C library's on every
processor. [`container/original/ldsc_original.def`](../container/original/ldsc_original.def)
builds it as an Apptainer image, without root, with the pip installation beside it:

```bash
apptainer build ldsc_original.sif container/original/ldsc_original.def
apptainer exec ldsc_original.sif ldsc --h2 ...        # the reference installation
apptainer exec ldsc_original.sif ldsc-pip --h2 ...    # numpy and scipy from pip (OpenBLAS)
```

**The original against itself.** LDSC has no random numbers. What its output depends on
besides its input is the linear algebra library under numpy. With the reference BLAS and
LAPACK two runs give the same bytes (the bundled key was generated several times). With
numpy and scipy from pip the library is OpenBLAS, which picks its code by processor and
number of threads, so its last digits are not the same on every machine; identity is
therefore asked with the reference installation. How far the other installations are from
it is measured below.

### Other installations of the original, on the public campaign

The same calls were run with two other installations of the original, on the machine of
the campaign (Intel Xeon Platinum 8358), and compared with the reference installation.

| Installation | LD scores | Munging | Printed results (`.log`) of `--h2` and `--rg` | Numbers printed in full (`.cov`, `.delete`, `.part_delete`, `.results`) |
|---|---|---|---|---|
| CBIIT/ldsc `128f996`, numpy and scipy from pip (OpenBLAS 0.3, one thread) | 22 chromosomes, and 3 with annotations: the same files | 4 GWAS: the same files | the same lines | last digits differ: in 1,577 of 1,604 numbers of the `--h2` files, by at most 2.6e-14 relative |
| bulik/ldsc 1.0.1 on Python 2.7 (numpy 1.16.6, pandas 0.20.3, scipy 0.18.1; [`ldsc_py2.def`](../container/original/ldsc_py2.def)) | chromosome 22: the same file | stops on three of the four tables (`Columns ['P'] are expected to be numeric`); the fourth: the same file | the same estimates; the `--rg` summary table prints its p-values as `1.1056e-14` where the new version prints `0.0000` | last digits differ, by at most 2.4e-14 relative |

So on this machine the choice of installation changes nothing that ldsc prints with its
usual number of digits, and ldsc_fast, which is identical to the reference installation,
agrees with a pip installation to the same extent. The pip installation is about four times
faster than the reference installation on LD scores (OpenBLAS against the reference BLAS in
the one matrix product that takes the time), which is why [BENCHMARKS.md](BENCHMARKS.md)
gives both.

## What is compared

For a call: standard output, the exit status, and every file it writes, byte for byte. A
`.gz` or `.bz2` file is compared decompressed (the compressed bytes hold a time and depend
on the compressor). In standard output and in a `.log` the lines `Beginning analysis at`,
`Analysis finished at`, `Total time elapsed` and `Conversion finished at` are masked, and of
a Python traceback the first line and the line with the error are kept (ldsc_fast prints
`Traceback (most recent call last):` and `ErrorClass: message`, without stack lines).

**Platforms.** Linux x86-64 is the reference platform, and everything above was run there.
A release holds the binary for it; on Linux arm64, macOS and Windows ldsc_fast is built from
source. What is known about those platforms:

* Nothing is taken from the platform's maths library: the summation, linear algebra,
  special functions and number formatting are fast_core's portable code, which fast_core
  tests on all four platforms before each of its releases.
* What ldsc_fast has of its own that depends on the processor is the vector code of the LD
  scores (AVX2). It has a portable path beside it, and the tests run that path on Linux
  x86-64 behind a switch (`LDSC_FAST_NO_AVX2=1`): the 58 LD score calls of the key in exact
  mode, and in the default mode through its three kernels (tables with vector instructions,
  tables without, pair by pair), give the original's bytes. Chromosome 22 of the public
  campaign through the portable path gives the original's file in both modes.
* `cargo check --release --tests` passes for the Linux arm64, macOS arm64 and Windows x86-64
  targets.
* No workflow of this repository runs on those platforms. That is weaker than running the
  tests there. One run did, on 3 December 2026, before the organisation stopped such runs:
  on macOS arm64 the whole bundled key and `selftest` gave the reference's bytes; the Linux
  arm64 and Windows jobs of that run were cancelled before they finished.
* `selftest` (five calls, every byte) and `cargo test --release` (the whole key) check a
  build on the machine where it is made.

## The bundled answer key

`tests/golden`, made by [`validation/golden/make_golden.py`](../validation/golden/make_golden.py)
inside the container of the original; `cargo test` runs all of it without the original
installed. Synthetic data only: a panel of 122 people on three chromosomes (1,600 SNPs,
with missing calls, rare and monomorphic SNPs, strand-ambiguous alleles), four overlapping
annotations, two cell-type annotations, continuous values for bins, and seven simulated
traits with their GWAS tables in several layouts.

| Group | Calls | What they cover |
|---|---:|---|
| `l2_*` | 58 | windows in cM, kb and SNPs; chunk sizes; `--maf`, `--keep`, `--extract`; `--annot`, `--thin-annot`; `--pq-exp`, `--per-allele`; `--print-snps`; `--cts-bin` with one and two variables; whole-chromosome windows; 12 calls the original stops on |
| `h2_*` | 47 | one LD score, constrained and free intercept, two-step, `--chisq-max`, `--n-blocks`, `--M`, `--not-M-5-50`, liability scale, printed covariances and delete values, partitioned with 4, 5 and 12 annotations, `--overlap-annot` with and without `.frq` files and with a missing value in an annotation file, a trait with negative heritability, 10 calls the original stops on |
| `rg_*` | 24 | two to five traits, constrained intercepts, liability scale, two-step, `--chisq-max`, partitioned LD scores, a missing file among the traits, alleles that do not match, strand-ambiguous SNPs |
| `cts*`, `err_nothing` | 8 | `--h2-cts`: the original's error; a call that selects no analysis |
| `munge_*` | 39 | p-values with effect, odds ratio, Z or log-odds; N, cases and controls, `--N`, `NSTUDY`; INFO and frequency filters; `--merge-alleles`; `--daner`, `--daner-n`; `--a1-inc`; chunks of 7 to 300 rows; `.gz` and `.bz2`; p-values of 0, above 1 and at the smallest double; 12 calls the original stops on |
| `annot_*` | 6 | `make_annot.py` from a BED file (merged and not) and from a gene set |
| `fixed_*` | 14 | corrections of the default mode (`--h2-cts`, `--rg` with alleles that do not match, `--info-list`, small p-values in the `--rg` log), against the original with the same lines changed |

## The public campaign

**Panel.** The 633 European samples of the 1000 Genomes high-coverage panel on GRCh38, as
PLINK files per chromosome; 11,344,198 SNPs with a minor allele frequency above 0.01.
The files have no genetic map, so the windows are 1 Mb (`--ld-wind-kb 1000`).

**LD scores.** `--bfile <chr> --l2 --ld-wind-kb 1000 --maf 0.01` for the 22 autosomes with
the original, with `ldsc_fast --exact` and with `ldsc_fast`.

**Summary statistics.** Four GWAS from the GWAS Catalog, harmonised tables: LDL cholesterol
(GCST90239658), triglycerides (GCST90239664), total cholesterol (GCST90239676), coronary
artery disease (GCST90132314). `validation/public/gwas_prep.py` writes for each a table with
the SNPs named as the panel names them, restricted to every seventh SNP of the panel with
single-base alleles (1,484,102 SNPs: the SNPs of the regressions, as HapMap 3 is used with
the published LD scores).

**Regressions.** `munge_sumstats.py` on the four tables; `--h2` of each trait plain, with
`--intercept-h2 1`, without the two-step cut-off and on the liability scale, each with
`--print-cov --print-delete-vals`; `--rg` of the four traits in five calls (two orders,
`--two-step 30`, constrained intercepts, printed delete values). The reference and weight
LD scores of the regression SNPs are computed once and read by both programs.

**Annotations.** Two BED files of the windows around the lead variants of the LDL and of the
CAD GWAS; `make_annot.py` on both for chromosomes 20 to 22 (6 files). Its files are longer
than the panel where SNPs share a position ([LDSC_NOTES.md](LDSC_NOTES.md)), so the
annotation files of the next steps were written from the same BED files with one row per
SNP of the panel. LD scores of chromosomes 20 to 22 with three annotation columns (all
SNPs and the two window sets); `--h2 --overlap-annot --not-M-5-50 --print-coefficients` of the four
traits; `--h2-cts` of two traits with the two window sets as cell types, against the
original with its line corrected.

## The two modes compared

The default mode differs from the exact mode in four named ways.

| Change | What differs | Runs that differ | Largest difference | Discrete differences |
|---|---|---:|---:|---:|
| LD from genotype counts | the last digits of every correlation, hence of an LD score before it is printed with three decimals | 0 of 88 files | none after printing (11,344,198 LD scores, and those of 3 chromosomes with 3 annotations) | none: no selection depends on an LD score |
| `--h2-cts` runs | the call does not stop | every call | not comparable | the stop itself |
| `--rg` keeps going past SNPs whose alleles do not match | the pair of traits is estimated instead of stopping | pairs with such SNPs (none after `--merge-alleles`) | not comparable | the stop itself |
| `munge_sumstats --info-list` runs | the call does not stop | every call with the option | not comparable | the stop itself |
| `munge_sumstats` keeps SNPs with a p-value below the smallest double | the SNPs are in the `.sumstats.gz`, with one more line in the log | 3 of the 4 public GWAS (117, 179 and 143 SNPs) | `--rg` of these traits: 0.2541, 0.9373, 0.2021 without the SNPs, 0.2844, 0.9539, 0.2134 with them; `--h2` the same (its chi-square limit removes them) | which SNPs are in the regression |
| `--rg` prints p-values below 0.0001 in full | the p column of the summary table, and `P: 0.` for a Z above 38 | tables with such a p-value | none: only how a number is printed | none |

On the public campaign the default mode wrote the same files as the exact mode for LD
scores, `--h2` and partitioned `--h2` (the four GWAS have no SNP whose alleles do not match
after the preparation, and no call used `--info-list`). Munging differs for the three GWAS
with p-values below the smallest double, by those SNPs and one line of the log, and the
`--rg` logs differ in how small p-values are printed; both are compared with the original
that has the same rule. The
difference of the LD kernel is below what three decimals show; a panel with other
frequencies can show a last printed digit that differs, and `--exact` is there for that.

## Running it

The bundled key, without the original:

```bash
cargo test --release            # 196 calls against the stored output of the original
target/release/ldsc_fast selftest
```

The public campaign needs the container of the original, the panel as PLINK files per
chromosome and the four GWAS tables; the scripts are in `validation/public`
(`gwas_prep.py`, `compare_dirs.py`) and the run lines are those of "The public campaign"
above, each for the original (`apptainer exec ldsc_original.sif ldsc ...`), for
`ldsc_fast --exact` and for `ldsc_fast`:

```bash
python3 validation/public/gwas_prep.py 'panel_chr{chr}' in GCST90239658.h.tsv.gz ...
python3 validation/public/compare_dirs.py h2_orig h2_exact h2_default
```

The bundled key is rebuilt with
`apptainer exec --bind $PWD ldsc_original.sif /opt/ref/bin/python validation/golden/make_golden.py tests/golden`.
