# ldsc_fast (notes for scripts and AI agents)

LD score regression: LD scores, SNP heritability, partitioned heritability, genetic
correlation, cell-type analysis, with the munging of summary statistics and the making of
annotation files. A reimplementation of [CBIIT/ldsc](https://github.com/CBIIT/ldsc) (the
Python 3 version of bulik/ldsc) that takes the same options and writes the same files.

## Part 1: using the tool

### What of the original is here, and what is not

ldsc_fast covers all three programs of CBIIT/ldsc, the Python 3 version of bulik/ldsc.

| Here | As |
|---|---|
| `ldsc.py`, every option (49): `--l2`, `--h2`, `--rg`, `--h2-cts`, partitioned heritability | `ldsc_fast ...` |
| `munge_sumstats.py`, every option (29) | `munge-sumstats` |
| `make_annot.py`, every option (7) | `make-annot` |

| Not here | Why |
|---|---|
| The web application of the CBIIT repository around the same functions | a service, not computation |
| bulik/ldsc 1.0.1 (Python 2) as a second reference | compared on public data in `docs/VALIDATION.md`, not reproduced digit for digit |

To have a part added, look first whether it is listed here, then propose it in an issue of
[fast-genetics/skills](https://github.com/fast-genetics/skills/issues) that names this tool: a part
of LDSC is added to this tool, not made as a new one. The method is the
[`extend-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/extend-tool/SKILL.md).

### When to use it

* Any time you would run `ldsc.py`, `munge_sumstats.py` or `make_annot.py`. The command line
  is the original's with the program name changed.
* The gain is largest in `--l2` (LD scores), which is where the original spends hours, and
  in runs over many traits. A single `--h2` of one trait takes the original under a minute;
  there the gain is not having to install Python 3.13 with pinned packages.
* Speed, measured on the 22 autosomes of a panel of 633 people (11.3 million SNPs), one run
  at a time on a machine with four cores, against the original installed with pip (numpy
  and scipy on OpenBLAS, one thread because it has no option for more): LD scores take
  3,545 CPU seconds in the original and 595 in ldsc_fast on one thread (6.0 times less),
  and 410 seconds on the clock on four threads against 3,592 (8.8 times faster). `--exact`
  is about as fast as the pip installation (3,410 CPU seconds). Munging takes 4.8 times
  less CPU time, `--h2` 2.4 times, `--rg` 1.8 times. Every figure is in `docs/BENCHMARKS.md`.
* `--exact` gives the files of the original byte for byte, its errors included. Use it to
  reproduce or to continue an analysis made with the original. Without it you get the
  default mode: five corrections of the original's errors and LD computed from genotype
  counts (see "The two modes").

### Getting it

On Linux x86-64 one file, nothing else to install: `ldsc_fast-x86_64-linux` from
<https://github.com/fast-genetics/ldsc_fast/releases/latest>, or the Apptainer image of the
release, or `apptainer pull docker://ghcr.io/fast-genetics/ldsc_fast:latest`. On Linux
arm64, macOS and Windows build it from source: `cargo build --release` in a clone of the
repository (a Rust toolchain is all it needs). Check it with `ldsc_fast selftest`: five
bundled calls, every byte compared with the original's (identity on every platform, no
tolerance); it prints `... 5 calls, 9 files, every byte: ok` and exits 0, or prints
`selftest FAILED:` with the first line that differs and exits 1.

### Commands

```bash
# LD scores of one chromosome (as ldsc.py --bfile ... --l2 ...)
ldsc_fast --bfile panel.22 --l2 --ld-wind-cm 1 --out ld/base.22
ldsc_fast --bfile panel.22 --l2 --ld-wind-kb 1000 --annot annot.22.annot.gz --out ld/annot.22
# summary statistics of a GWAS to the .sumstats format
ldsc_fast munge-sumstats --sumstats gwas.txt.gz --N 50000 --merge-alleles w_hm3.snplist --out trait
# heritability, partitioned heritability, genetic correlation, cell types
ldsc_fast --h2 trait.sumstats.gz --ref-ld-chr ld/base. --w-ld-chr ld/weights. --out trait_h2
ldsc_fast --h2 trait.sumstats.gz --ref-ld-chr ld/annot. --w-ld-chr ld/weights. --overlap-annot --frqfile-chr panel. --out trait_part
ldsc_fast --rg t1.sumstats.gz,t2.sumstats.gz,t3.sumstats.gz --ref-ld-chr ld/base. --w-ld-chr ld/weights. --out t1_rg
ldsc_fast --h2-cts trait.sumstats.gz --ref-ld-chr ld/annot. --w-ld-chr ld/weights. --ref-ld-chr-cts cell_types.ldcts --out trait_cts
# an annotation file from a BED file or a gene set
ldsc_fast make-annot --bed-file regions.bed --bimfile panel.22.bim --annot-file regions.22.annot.gz
ldsc_fast selftest        # five bundled calls against the stored output of the original
ldsc_fast version
```

* Every option of `ldsc.py` (49), `munge_sumstats.py` (29) and `make_annot.py` (7) is taken
  under its name, with its default, and abbreviated as argparse allows. `--pickle` and
  `--return-silly-things` are accepted and do nothing, as in the original.
* Inputs: PLINK `.bed/.bim/.fam`; `.annot[.gz]`; `.l2.ldscore.gz`, `.l2.M`, `.l2.M_5_50`
  (also those of the original and the published ones); `.sumstats[.gz]`; any table
  `munge_sumstats.py` reads (plain, `.gz`, `.bz2`). Tables are read as pandas reads them:
  the same column types, the same numbers.
* Outputs: the files of the original under the same names, and `<out>.log`. The log is the
  original's except for the two lines with the time. In the default mode the log also says
  what a correction changed: one more line in the munging log (see "A p-value below the
  smallest double"), and p-values printed in full in the table of the `--rg` log.
* `--l2` uses all cores by default; `RAYON_NUM_THREADS=1` for one. The result does not
  depend on the number of threads.
* Exit status: 0; 1 where the original stops with an error (the log ends with the error, as
  `ErrorClass: message`, without Python's stack lines); 2 for a command line argparse rejects.

### The two modes

| | `--exact` | default |
|---|---|---|
| LD between two SNPs | the sum over the individuals of the products of the standardised genotypes, in the original's order | the same quantity from the counts of the genotype pairs; last digits can differ, the printed three decimals did not in 11.3 million SNPs (docs/VALIDATION.md) |
| `--h2-cts` | stops with the original's `TypeError` | runs |
| `--rg` with SNPs whose alleles do not match | stops for that pair of traits with the original's `KeyError` | those SNPs are removed, as the log says |
| `munge-sumstats --info-list` | stops with the original's error | runs |
| `munge-sumstats`, a P written below the smallest double (4.9e-324), e.g. `3.98e-1006` | reads it as 0 and removes the SNP | keeps the SNP, \|Z\| from the text; the log says how many. A P written as `0` is removed in both modes |
| `--rg` log, a p-value below 0.0001 | the summary table prints `0.0000`; below the smallest double (Z above about 38) the original prints `0.` | printed in full (`1.1056e-14`); one below the smallest double is computed from its Z (`1.0033e-1018`) |

Everything else is the same in both modes. `docs/LDSC_NOTES.md` has the details.

### What goes wrong

* `--ld-wind-cm` needs centimorgans in the third column of the `.bim` file; with zeros there
  every SNP is its own window. Use `--ld-wind-kb`.
* `--h2-cts` needs chromosome-split files (`--ref-ld-chr`).
* With `--rg` the two-step estimator is off unless `--two-step` is given (so in the
  original). With `--h2` it is on by default for one LD score column.
* `--overlap-annot` reads `<ref-ld prefix><chr>.annot[.gz]` beside the LD scores, and the
  `.frq` files of `--frqfile-chr` unless `--not-M-5-50`.
* LD scores computed with other windows, panels or MAF filters are other numbers; identity
  is with the original on the same input.
* **A p-value below the smallest double** (4.9e-324; a table of a very large study writes
  it as text such as `3.98e-1006`, which every parser reads as 0): the original's
  `munge_sumstats.py` removes these SNPs, the strongest of the study. The default mode of
  `munge-sumstats` keeps them, takes |Z| from the text of the P column, and says so in the
  log (`Read n p-values below the smallest double (4.9e-324) from their text; the original
  removes these SNPs.`). A P written as `0`, or negative, or above 1 is removed in both
  modes and counted in the log (`Removed n SNPs with out-of-bounds p-values`). `--exact`
  removes all of them, as the original does. `--h2` removes these SNPs later anyway
  (chi-square cut-off); `--rg` has no cut-off unless `--chisq-max` is given, so there they
  change the result (public campaign: genetic correlations of 0.2541 to 0.2844, 0.9373 to
  0.9539 and 0.2021 to 0.2134). Tell the user when either count is not 0, and that files
  munged with 0.1.0 from such a table lack these SNPs: munge them again. The munging is the
  only place that reads a p-value; nothing else does. The `--rg` log prints a p-value below
  0.0001 in full, and computes one below the smallest double from its Z. Tests:
  `tests/tiny_p.rs`; decided in fast-genetics/skills#41. See docs/LDSC_NOTES.md.

* **`make-annot` with two variants at one position** (multi-allelic sites split into rows):
  inside an annotated region each of them gets a row per variant at that position, so the
  annotation file is longer than the `.bim` and no longer lines up with it, and `--l2
  --thin-annot` does not notice. Both modes do what the original does, whose maintainers
  expect one variant per position (bulik/ldsc#493). Give a `.bim` with unique positions.

* **`make-annot --bed-file` with zero-width records** (start == end, an insertion in UCSC
  coordinates, e.g. from the `snp151` track): both modes do what bedtools does inside the
  original. A record alone marks the SNP before it (BP = start) and the one after it
  (BP = start + 1); next to an interval (within one base) it extends the interval by a base;
  inside an interval it changes nothing. A zero-width record at position 0 stops the original
  ("Unable to add record to tree") and stops `make-annot` with exit status 1 and a message
  that names the file. ldsc_fast 0.1.0 to 0.1.2 marked nothing for these records, without a
  message: make the annotation again. Ordinary intervals are unchanged. Test:
  `tests/zero_width.rs`. See docs/LDSC_NOTES.md.

### Do not

* Do not mix LD scores of the default mode into an analysis that must be byte-identical to
  one made with the original: use `--exact` for the LD scores too.
* Do not expect the pip installation of the original to give the same last digits as the
  reference installation on every machine; its printed results are the same in everything
  tested (docs/VALIDATION.md).

## Part 2: improving this repository

```bash
./build.sh                      # target/release/ldsc_fast -> bin/ldsc_fast, then selftest
cargo test --release            # the bundled answer key (tests/golden): 196 calls, every byte
LDSC_FAST_ONLY=rg_ cargo test --release      # only the calls whose name starts with rg_
LDSC_FAST_NO_AVX2=1 ldsc_fast --l2 ...        # the portable path of the LD kernels on a machine with AVX2: must give the same files
LDSC_FAST_PLAIN=1 ldsc_fast --l2 ...          # default mode with the counts taken pair by pair, not from tables: the same files
LDSC_FAST_PROFILE=1 ldsc_fast ...             # where the time goes, on standard error
python3 validation/golden/run_port.py target/release/ldsc_fast tests/golden /tmp/work h2_    # the same, with the first differing line of each file
```

| File | Holds |
|---|---|
| `src/main.rs` | the three programs, the order of the original's checks, errors and exit statuses, `--exact` |
| `src/args.rs` | the options as argparse reads them, and the "Call:" header of the log |
| `src/ldscore.rs` | the `.bed` reader, the filters, the windows, the LD score sums (exact loop and the count kernel) |
| `src/l2.rs` | `ldsc.py --l2`: annotations, bins, filters, the output files and the summaries |
| `src/jackknife.rs`, `src/regress.rs` | the block jackknife, the re-weighted least squares, `Hsq`, `Gencov`, `RG` and their summaries |
| `src/sumstats.rs` | reading and merging LD scores and summary statistics; `--h2`, `--rg`, `--h2-cts`, the overlap table |
| `src/munge.rs`, `src/annot.rs` | `munge_sumstats.py`, `make_annot.py` |
| `src/tbl.rs`, `src/show.rs` | tables through `fast_pandas::io`; the printed frames through `fast_pandas::display` |
| `src/selftest.rs` | `ldsc_fast selftest`: five bundled calls, every byte compared with the original's |
| `tests/golden`, `tests/golden.rs` | the answer key and its comparison |
| `tests/zero_width.rs`, `tests/zero_width/` | zero-width BED records in `make-annot`: 1,529 cases against what the original writes (`cases.tsv`, made by `validation/golden/make_zero_width.py`) |
| `tests/tiny_p.rs`, `tests/tiny_p/` | p-values below the smallest double in munging: default mode against the original with the same rule (`expected.sumstats`), `--exact` against the unchanged original |
| `validation/golden` | `make_data.py`, `make_golden.py` (run inside the container of the original), `run_port.py` |
| `validation/public` | the public campaign, in the order it is run (see `docs/VALIDATION.md`, "Running it"): `01_download.sh` (1000 Genomes 30x and four GWAS), `02_build_panel.sh` (PLINK files of the 633 European samples), `gwas_prep.py` (the regression SNPs and the GWAS tables), `run_campaign.sh` (the original, `ldsc_fast --exact` and `ldsc_fast` on all of it, then the comparison), `compare_dirs.py` (the comparison), `patch_tiny_p.py` (the original with the two p-value rules of the default mode) |
| `validation/sampled.py`, `validation/bench` | timing: one command through `/usr/bin/time` with CPU and memory sampled; `scaling.sh` and `collect_scaling.py` make its section on scaling; `collect.py` and `plot_bench.R` make `docs/BENCHMARKS.md` and the charts of `docs/img` from the timing files |
| `container/original` | the recipe of the original's container (`ldsc_original.def`; `ldsc_py2.def` for bulik/ldsc 1.0.1, a comparison only) |
| `examples/run.sh`, `examples/expected` | a runnable example on the synthetic panel, compared with the original's output |
| `docs/` | `VALIDATION.md`, `BENCHMARKS.md`, `LDSC_NOTES.md` (the errors and oddities of the original), `releases/vX.Y.Z.md`, `img/` (the charts of the README), `results/runs.tsv` (the totals of every timed run of the benchmark) |

Rules:

* A change to a code path that affects results comes with the answer key rerun
  (`cargo test --release`), and for `src/ldscore.rs`, `src/regress.rs`, `src/jackknife.rs`,
  `src/sumstats.rs` and `src/munge.rs` with the public campaign of `docs/VALIDATION.md`
  (`validation/public/run_campaign.sh`).
* Raising the tag of a shared crate (`fast_core`) is not a change to a code path that affects
  results: a released routine there never changes a bit, and that repository's CI holds it
  to that. It comes with the bundled key (`cargo test --release`), which CI runs on the pull request, and
  with nothing more; the public campaign is for changes to the code of this repository.
  The pull request is opened by the crate's release, and says whether a routine used here
  was rewritten: then see [CONTRIBUTING.md, "Raising a pin"](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md#raising-a-pin).
* The order of floating-point operations is part of the result. Do not reorder a sum, fuse
  a multiplication and an addition, or call the platform's maths library; what NumPy, SciPy
  and pandas compute comes from `fast_core`, and a missing routine is added there with its
  own answer key.
* **A correction or a speed-up that leaves the original's path** gets a switch on
  `crate::exact()`, a call in the answer key that shows it (for a correction: the original
  with the same lines changed, in `make_golden.py`, named `fixed_*`), a row in the table of
  "The two modes" above, a paragraph in `docs/LDSC_NOTES.md` and the count of what changed
  in `docs/VALIDATION.md`. Every error written down in `docs/LDSC_NOTES.md`, corrected or
  not, gets its **Upstream:** line there (report it to LDSC's maintainers or not, and why),
  by the rule of the `port-tool` skill, step 7; no agent files a report on its own.
* **A new bundled case:** add the call to `validation/golden/make_golden.py`, regenerate
  (`apptainer exec --bind $PWD ldsc_original.sif /opt/ref/bin/python validation/golden/make_golden.py tests/golden`),
  and commit data and expected output together. Synthetic data only.
* **CI minutes:** no budget; count them at a release with `ci_minutes.sh` of the port-tool
  skill and report the number. `ci.yml` runs once per pull request and on main.
  No workflow runs on macOS, Windows or Linux arm64.
* **Releasing:** merge a pull request that raises `version` in `Cargo.toml` and adds
  `docs/releases/vX.Y.Z.md`. `release.yml` then builds and tests the Linux x86-64 binary and
  the Apptainer image, tags the commit, publishes the release and pushes the Docker image.
  Nobody makes a tag or an image by hand. Started by hand, it builds and tests and
  publishes nothing.
* **Platform-specific code** (the AVX2 kernels of `src/ldscore.rs`) keeps a portable path
  beside it, which `cargo test` runs behind `LDSC_FAST_NO_AVX2=1`; before a release also
  run `cargo check --release --tests --target` for `aarch64-unknown-linux-gnu`,
  `aarch64-apple-darwin` and `x86_64-pc-windows-msvc`.
* Commit authors must not carry a machine's user or host name.
* The rules for contributions: [CONTRIBUTING.md](CONTRIBUTING.md).

## What must never be written here

This repository is public, with its whole history: every
commit of every branch, commit messages, branch names, release files, container images, CI
logs, and the text of issues, pull requests and their comments. A session that has worked on
a cluster or with private data knows things that must not arrive here. Before every commit,
push, issue, pull request and comment, read what you are about to write and look for:

* **Restricted data and what is derived from it:** genotypes, per-variant statistics, LD
  matrices, per-locus or per-sample results. Aggregate counts and timings of a private run
  may be reported, marked as private, if its data access agreement allows it; if you do not
  know that it does, ask.
* **What identifies an unpublished analysis:** the names of its cohorts, datasets, traits or
  studies, its dates, its design, the names of its pipeline stages, its file layout. Write
  "a private production run", not what it was.
* **Where the work ran:** the names of clusters, partitions, queues, accounts and projects,
  host names, user names, home and scratch paths, job logs and job ids.
* **Credentials:** tokens, keys, passwords, and the contents of environment variables.
* **Links into private places:** private documents, internal chats, private repositories.

Test data and examples are synthetic or public and downloadable, never a piece of private
data cut small. Validation scripts that are committed run on public data only; a script
written for a private run stays out of the repository.

If you are not sure whether something may be said, do not write it: describe it in general
terms and ask the person who directs the work. If you find that something of this kind is
already in the repository, in an issue or in a pull request, say so to that person at once,
without repeating it in a new public text, and do not rewrite history on your own.

## Contributing, and where the work is tracked

The organisation's rules are written in one place and hold here:
[CONTRIBUTING.md of fast-genetics/skills](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md).
Read it before starting work: where issues are filed and how work is tracked, who merges a
pull request (the rule differs for members of the organisation and for contributors from
outside), and the bar a tool must meet. The method for making a tool is the
[`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/SKILL.md).
