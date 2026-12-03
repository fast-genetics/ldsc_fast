# ldsc_fast (notes for scripts and AI agents)

LD score regression: LD scores, SNP heritability, partitioned heritability, genetic
correlation, cell-type analysis, with the munging of summary statistics and the making of
annotation files. A reimplementation of [CBIIT/ldsc](https://github.com/CBIIT/ldsc) (the
Python 3 version of bulik/ldsc) that takes the same options and writes the same files.

## Part 1: using the tool

### When to use it

* Any time you would run `ldsc.py`, `munge_sumstats.py` or `make_annot.py`. The command line
  is the original's with the program name changed.
* The gain is largest in `--l2` (LD scores), which is where the original spends hours, and
  in runs over many traits. A single `--h2` of one trait takes the original under a minute;
  there the gain is not having to install Python 3.13 with pinned packages.
* `--exact` gives the files of the original byte for byte, its errors included. Use it to
  reproduce or to continue an analysis made with the original. Without it you get the
  default mode: three errors of the original corrected and LD computed from genotype counts
  (see "The two modes").

### Getting it

On Linux x86-64 one file, nothing else to install: `ldsc_fast-x86_64-linux` from
<https://github.com/fast-genetics/ldsc_fast/releases/latest>, or the Apptainer image of the
release, or `apptainer pull docker://ghcr.io/fast-genetics/ldsc_fast:latest`. On Linux
arm64, macOS and Windows build it from source: `cargo build --release` in a clone of the
repository (a Rust toolchain is all it needs). Check it with `ldsc_fast selftest`.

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
  original's except for the two lines with the time.
* `--l2` uses all cores by default; `RAYON_NUM_THREADS=1` for one. The result does not
  depend on the number of threads.
* Exit status: 0; 1 where the original stops with an error (the log ends with the error, as
  `ErrorClass: message`, without Python's stack lines); 2 for a command line argparse rejects.

### The two modes

| | `--exact` | default |
|---|---|---|
| LD between two SNPs | the sum over the individuals of the products of the standardised genotypes, in the original's order | the same quantity from the counts of the genotype pairs; last digits can differ, the printed three decimals did not in 9 million SNPs (docs/VALIDATION.md) |
| `--h2-cts` | stops with the original's `TypeError` | runs |
| `--rg` with SNPs whose alleles do not match | stops for that pair of traits with the original's `KeyError` | those SNPs are removed, as the log says |
| `munge-sumstats --info-list` | stops with the original's error | runs |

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
* **A p-value stored as 0** (below 4.9e-324 in a table of a very large study):
  `munge-sumstats` removes these SNPs, as the original does, and counts them in the log
  (`Removed n SNPs with out-of-bounds p-values`). They are the strongest SNPs of the study.
  `--h2` removes them later anyway (chi-square cut-off); `--rg` has no cut-off unless
  `--chisq-max` is given. Tell the user when the count is not 0. Nothing else in ldsc_fast
  reads a p-value. See docs/LDSC_NOTES.md; whether the default mode should keep them is an
  open decision.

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
| `src/selftest.rs` | `ldsc_fast selftest` |
| `tests/golden`, `tests/golden.rs` | the answer key and its comparison |
| `validation/golden` | `make_data.py`, `make_golden.py` (run inside the container of the original), `run_port.py` |
| `validation/public` | the scripts of the public campaign |
| `container/original` | the recipe of the original's container |

Rules:

* A change to a code path that affects results comes with the answer key rerun
  (`cargo test --release`), and for `src/ldscore.rs`, `src/regress.rs`, `src/jackknife.rs`,
  `src/sumstats.rs` and `src/munge.rs` with the public campaign of `docs/VALIDATION.md`.
* The order of floating-point operations is part of the result. Do not reorder a sum, fuse
  a multiplication and an addition, or call the platform's maths library; what NumPy, SciPy
  and pandas compute comes from `fast_core`, and a missing routine is added there with its
  own answer key.
* **A correction or a speed-up that leaves the original's path** gets a switch on
  `crate::exact()`, a call in the answer key that shows it (for a correction: the original
  with the same lines changed, in `make_golden.py`, named `fixed_*`), a row in the table of
  "The two modes" above, a paragraph in `docs/LDSC_NOTES.md` and the count of what changed
  in `docs/VALIDATION.md`.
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

This repository is public, or will be made public with its whole history at once: every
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

## Where the work is tracked

* The organisation's board is https://github.com/orgs/fast-genetics/projects/1.
* Every issue of the organisation is filed in one repository,
  [fast-genetics/skills](https://github.com/fast-genetics/skills/issues), whatever tool it is
  about, and is added to the board automatically. Do not file issues in the tool
  repositories or in `.github`.
* Labels: the tool (`cojo_fast`, `susie_fast`, `skills`, `org`), `new-tool`, and what an issue
  waits for (`decision`, `needs-owner`, `needs-cluster`).
* Before starting work, read the open issues; when work is done, tick its boxes or close the
  issue and name the commit. A project board cannot be read through a repository's API, so
  an agent without access to it reads the issue list instead, which holds the same items:
  `gh api "repos/fast-genetics/skills/issues?state=open&per_page=100"`.
* The rules for contributions are in
  [CONTRIBUTING.md](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md), the
  method for making a tool in the
  [`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/SKILL.md).
