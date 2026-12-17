<h1 align="center">ldsc_fast</h1>

<p align="center"><b>LD score regression: LD scores, heritability, genetic correlation.<br>The output of <code>ldsc</code>, byte for byte, LD scores 8.8× faster on four cores, with 6× less CPU time.</b></p>

<p align="center">
  <a href="https://github.com/fast-genetics/ldsc_fast/releases/latest"><img alt="release" src="https://img.shields.io/github/v/release/fast-genetics/ldsc_fast?color=2a78d6"></a>
  <a href="LICENSE"><img alt="license" src="https://img.shields.io/badge/license-GPL--3.0-2a78d6"></a>
  <a href="#install"><img alt="platform" src="https://img.shields.io/badge/platform-Linux%20x86--64%20binary%20%7C%20others%20from%20source-59636e"></a>
  <a href="docs/VALIDATION.md"><img alt="validated" src="https://img.shields.io/badge/validated-196%20calls%20%2B%2011.3M%20LD%20scores%2C%200%20different-1baf7a"></a>
</p>

| 8.8× faster | 6.0× less CPU time | 0 of 11,344,198 | 1 file |
|:---:|:---:|:---:|:---:|
| LD scores of a genome on four cores: 7 minutes against an hour for ldsc installed with pip, which can use one core only | the same LD scores with one thread each | LD scores differ from ldsc | no Python, no packages |

ldsc_fast is a rewrite in Rust of LDSC, the standard tool for SNP heritability, partitioned
heritability and genetic correlation from GWAS summary statistics: `ldsc.py`,
`munge_sumstats.py` and `make_annot.py`. It takes the same options and writes the same
files. It does not change the method: in exact mode it repeats the original's arithmetic
step for step, with NumPy's, SciPy's and pandas' own ways of adding, solving, reading and
printing numbers, so the files are the same to the last byte.

The original is [CBIIT/ldsc](https://github.com/CBIIT/ldsc), the maintained Python 3 version
of [bulik/ldsc](https://github.com/bulik/ldsc). The time goes into LD scores: an hour for
a genome of this panel, more with more people and with annotations, and the original has
no option for a second core.

**ldsc_fast uses all cores.** Every laptop, workstation and cluster node has several, and
the original leaves all but one idle. On a four-core machine the LD scores of a genome take
7 minutes instead of an hour (8.8× faster); on one thread they take 10 minutes (6.0× less
CPU time). The files are the same whatever the number of threads
(`RAYON_NUM_THREADS=1` for one thread).

A heritability or a genetic correlation of one trait takes the original seconds, and there
the gain is smaller (2.4× for `--h2`, 1.8× for `--rg`, 4.8× for munging); these steps run
on one thread in both programs, and what you gain is one file instead of an installation of
Python with pinned packages.

`--exact` repeats the original's sums in the original's order and is as fast as the
optimised BLAS under a pip installation. The default mode computes the same correlations
from genotype counts; on this campaign it wrote the same LD score files.

Two charts of the same runs follow: the first is time on the clock, the second is
processor time.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/wall-time-dark.svg">
  <img alt="Wall time of ldsc against ldsc_fast: LD scores of 22 chromosomes 60 minutes for ldsc on its one thread, 10 minutes for ldsc_fast on one thread and 7 minutes on four threads; munging 72 against 16 seconds; heritability 2 minutes against 70 seconds; genetic correlation 86 against 53 seconds" src="docs/img/wall-time-light.svg" width="760">
</picture>

<sub><b>Wall time</b>: seconds on the clock, one run at a time on a machine with four cores. ldsc (the pip installation, numpy and scipy on OpenBLAS) runs on one thread because it has no option for more; ldsc_fast computes LD scores on four threads (and on one, for comparison). Munging, heritability and genetic correlation run on one thread in both.</sub>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/cpu-time-dark.svg">
  <img alt="CPU time of ldsc against ldsc_fast on one thread each: LD scores of 22 chromosomes 59 minutes against 10 minutes; munging 70 against 14 seconds; heritability 115 against 49 seconds; genetic correlation 80 against 44 seconds" src="docs/img/cpu-time-light.svg" width="760">
</picture>

<sub><b>CPU time</b>: processor seconds (user plus system) of whole runs, every program on one thread, on the same machine and input. Both charts: LD scores of the 22 autosomes of the 1000 Genomes European panel (633 people, 11,344,198 SNPs, 1 Mb windows), and munging, heritability and genetic correlation of four public GWAS. Details: <a href="docs/BENCHMARKS.md">docs/BENCHMARKS.md</a>.</sub>

## Install

```bash
curl -L -o ldsc_fast https://github.com/fast-genetics/ldsc_fast/releases/latest/download/ldsc_fast-x86_64-linux
chmod +x ldsc_fast && ./ldsc_fast selftest
```

One file, nothing else to install: Linux on Intel or AMD, glibc 2.17 or newer, the reference
platform, where results are identical to the original. On other systems build it from
source, which needs a Rust toolchain and a minute:

```bash
git clone https://github.com/fast-genetics/ldsc_fast && cd ldsc_fast
cargo build --release && target/release/ldsc_fast selftest
```

| System | What was run |
|---|---|
| Linux, arm64 | compiles (`cargo check --release --tests`); never run |
| macOS on Apple silicon | the bundled answer key and `selftest` passed once, on 3 December 2026, with version 0.1.0; the public campaign was not run |
| Windows, x86-64 | compiles (`cargo check --release --tests`); never run |

Identity with the original is shown on Linux x86-64 only; nothing more is claimed for the
other systems. `selftest` runs five bundled calls and compares every byte they write with
what the original wrote: identity, on every platform, since ldsc_fast has no tolerance
check. It prints `...: 5 calls, 9 files, every byte: ok`, or `selftest FAILED:` and the first
line that differs. `cargo test --release` runs the whole answer key. Containers:
`docker run ghcr.io/fast-genetics/ldsc_fast:latest` (or
`apptainer pull docker://ghcr.io/fast-genetics/ldsc_fast:latest`), or the Apptainer image of
the release, `ldsc_fast-X.Y.Z-x86_64.sif`.

## Quick start

The command lines of the original, with the program name changed:

```bash
ldsc_fast --bfile panel.22 --l2 --ld-wind-cm 1 --out ld/base.22                         # ldsc.py --bfile ... --l2
ldsc_fast munge-sumstats --sumstats gwas.txt.gz --merge-alleles w_hm3.snplist --out t1   # munge_sumstats.py
ldsc_fast --h2 t1.sumstats.gz --ref-ld-chr ld/base. --w-ld-chr ld/weights. --out t1_h2   # ldsc.py --h2
ldsc_fast --rg t1.sumstats.gz,t2.sumstats.gz --ref-ld-chr ld/base. --w-ld-chr ld/weights. --out t1_t2
ldsc_fast make-annot --bed-file regions.bed --bimfile panel.22.bim --annot-file regions.22.annot.gz
```

It reads and writes the original's files (`.l2.ldscore.gz`, `.l2.M`, `.annot`, `.sumstats.gz`,
the log), so it can be mixed with the original and with published LD scores. A runnable
example is in [`examples/`](examples).

By default ldsc_fast runs with the changes listed under
[Errors of ldsc that are fixed here](#errors-that-are-fixed). `--exact` gives the original's
files exactly, errors included, for reproducing or continuing an existing analysis.

## Is it really the same?

| What was compared with the original | How much | Different |
|---|---:|---:|
| Everything `ldsc.py`, `munge_sumstats.py` and `make_annot.py` write (standard output, log, every result file, exit status) on synthetic data, including the calls the original stops on | 196 calls | **0** |
| `make_annot.py` on BED files with zero-width records (insertions, start = end): 29 hand-made and 1,500 random cases, both modes (`tests/zero_width`; 0.1.0 to 0.1.2 differed, see `docs/releases/v0.1.3.md`) | 1,529 cases | **0** |
| LD scores of the 22 autosomes of the 1000 Genomes European panel, 1 Mb windows: the `.l2.ldscore.gz`, `.l2.M`, `.l2.M_5_50` files and the log with its summaries | 11,344,198 SNPs | **0** |
| Munging of four public GWAS (LDL, triglycerides, total cholesterol, coronary artery disease) | 8 files | **0** |
| Heritability of the four traits in four variants (two-step, constrained, liability scale), with covariances and jackknife delete values in full precision | 64 files | **0** |
| Genetic correlation of the four traits, five calls | 23 files | **0** |
| LD scores with annotations, partitioned heritability with `--overlap-annot`, `make_annot` | 26 files | **0** |

This is the exact mode on Linux x86-64, the reference platform, where "the same" means the
same bytes in every file (a `.gz` file is compared decompressed, and the two lines of a log
that hold the time are left out). Identity is not claimed for the other platforms, because
the bundled cases and the public campaign were not run on them (table under
[Install](#install)). ldsc_fast takes nothing from the machine: the sums, the linear
algebra, the special functions and the reading and printing of numbers come with it (from
fast_core, which is tested on all four platforms), and the vector code of the LD scores has
a portable path that the tests run too, so the same bytes are what the design aims at. No
workflow of this repository runs on those platforms; `selftest` checks a build where it is
made. Every row can be reproduced from public or synthetic data:
[docs/VALIDATION.md](docs/VALIDATION.md).

**Which original.** CBIIT/ldsc at commit `128f996` with Python 3.13, numpy 2.4.3, pandas
2.3.3 and scipy 1.15.0, numpy and scipy on the reference BLAS and LAPACK. With numpy and
scipy from pip the linear algebra is OpenBLAS, whose last digits depend on the processor:
on the machine used here the pip installation wrote the same LD scores (all 22 chromosomes),
the same munged files and the same printed results as the reference installation, and its
jackknife delete values and covariances, printed with 18 digits, differed from it by at
most 3e-14 relative. It is also about four times faster than the reference installation on
LD scores, and it is what most people run, so **the speeds on this page are against the
pip installation**; the bytes are compared with the reference installation
([docs/VALIDATION.md](docs/VALIDATION.md)).

<a name="errors-that-are-fixed"></a>
<details>
<summary><b>Errors of ldsc that are fixed here</b></summary>

**`--h2-cts` cannot run.** The cell-type analysis selects columns by number from a table
whose columns have names, which pandas 2 refuses: every call stops with a `TypeError` at
its first regression. Here it runs, as the line was meant.

**`--rg` stops on the first SNP whose alleles do not match.** The SNPs whose alleles do not
fit between the two traits are removed and counted in the log, and the next line then
stops on the first of them with `Incompatible alleles in .sumstats files`. Here they stay
removed. Files munged with `--merge-alleles` have no such SNPs, in either program.

**`munge_sumstats.py --info-list` stops.** Two checks reject a table with more than one INFO
column, which is what the option is for. Here both let INFO columns through.

**`munge_sumstats.py` removes the strongest SNPs of a very large study.** A p-value below
the smallest double (4.9e-324), written as `3.98e-1006`, is read as 0, and SNPs with a
p-value of 0 are removed: 117 to 179 SNPs in three of the four public GWAS, which moves
their genetic correlations by up to 0.03. Here the size of such a p-value is taken from its
text and the SNP stays. A p-value written as `0` is removed as before.

**The `--rg` log prints a small p-value as `0.0000`.** The summary table has four decimals.
Here a p-value below 0.0001 is printed as `1.1056e-14`, and one below the smallest double
is computed from its Z score (`1.0033e-1018`) where the original prints `0.`.

Each correction is checked against the original with the same lines changed (14 calls of
the bundled answer key; the cell-type analysis of two public GWAS, the munging of four and
a `--rg` call: 13 files, 0 different).

One change of the default mode is not a correction but leaves the original's path of
operations:

* **The correlation of two SNPs is computed from the counts of their genotype pairs**, not
  as a sum of one product per person. It is the same quantity, so only last digits can
  differ: of the 11,344,198 LD scores of the public campaign, printed to three decimals as
  ldsc prints them, none differs. This is where the default mode gets its speed.

`--exact` turns all of this off. Long form, with the behaviour of the original that looks
odd and is reproduced: [docs/LDSC_NOTES.md](docs/LDSC_NOTES.md).

</details>

<details>
<summary><b>Commands and options</b></summary>

| Command | Program of the original | Options |
|---|---|---|
| `ldsc_fast ...` | `ldsc.py`: `--l2` with `--bfile`; `--h2`; `--rg`; `--h2-cts` | all 49, under their names: windows (`--ld-wind-cm`, `--ld-wind-kb`, `--ld-wind-snps`), `--annot`, `--thin-annot`, `--cts-bin`, `--extract`, `--keep`, `--maf`, `--pq-exp`, `--per-allele`, `--print-snps`, `--ref-ld[-chr]`, `--w-ld[-chr]`, `--overlap-annot`, `--frqfile[-chr]`, `--intercept-h2`, `--intercept-gencov`, `--no-intercept`, `--two-step`, `--chisq-max`, `--M`, `--not-M-5-50`, `--samp-prev`, `--pop-prev`, `--n-blocks`, `--print-cov`, `--print-delete-vals`, `--print-coefficients`, ... |
| `ldsc_fast munge-sumstats ...` | `munge_sumstats.py` | all 29 |
| `ldsc_fast make-annot ...` | `make_annot.py` | all 7 |
| `ldsc_fast selftest`, `ldsc_fast version` | | |

`--exact` on any of them. `--l2` uses all cores (`RAYON_NUM_THREADS=1` for one); the result
does not depend on the number of threads. The original has no option for more than one
core. Not ported: the web application of the CBIIT
repository (`app.py`). Everything in detail: [AGENTS.md](AGENTS.md).

</details>

<details>
<summary><b>How it was validated</b></summary>

An [independent held-out review](docs/VALIDATION.md#held-out-review) of v0.1.3 found 3,785 of 3,800 exact-mode calls identical on the first comparison, with every result file and exit status matching.

The bundled answer key is synthetic (a panel of 122 people on three chromosomes with 1,600
SNPs, simulated traits) and holds 196 calls of the three programs, among them the calls the
original stops on and 14 calls that check the corrections against the original with the
same lines changed. The public campaign uses the 633 European samples of the 1000 Genomes
high-coverage panel (11,344,198 SNPs) and four GWAS of the GWAS Catalog (LDL cholesterol,
triglycerides, total cholesterol, coronary artery disease): LD scores of the 22
autosomes (88 files), munging (8 files), `--h2` in four variants (64 files), `--rg` (23
files), LD scores with annotations and partitioned heritability (26 files), `--h2-cts`
against the original with its line corrected (4 files), and the default mode's munging and
`--rg` against the original with the same two rules for small p-values (9 files). Every
comparison came out with 0 different files (exact mode against the original, or the default
mode against the original with the same change). Behaviour of the original that
looks odd and is reproduced in both modes (for example, `--rg` uses the two-step estimator
only when `--two-step` is given) is listed in [docs/LDSC_NOTES.md](docs/LDSC_NOTES.md).

To repeat it: `cargo test --release` runs the bundled key without the original installed;
the scripts in [`validation/public`](validation/public) download the public data, run the
original in its container, `ldsc_fast --exact` and `ldsc_fast`, and compare the files
([docs/VALIDATION.md](docs/VALIDATION.md), "Running it").

</details>

<details>
<summary><b>Time and memory as the problem grows</b></summary>

Chromosome 22, CPU time on one thread each, against ldsc installed with pip; every pair of
runs wrote the same LD scores.

| What grows | From | To | CPU time, times less than ldsc |
|---|---|---|---|
| People in the panel | 250 | 3,202 | 5.7 at 250, 8.9 at 2,000, 7.5 at 3,202 |
| Window | 250 kb | 5 Mb | 4.9 at 250 kb, 6.5 at 1 Mb, 10.2 at 5 Mb |
| Annotation columns | 1 | 97 | 6.7 with 1, 4.4 with 10, 1.8 with 50, 1.4 with 97 |

* **Where the gain is small:** partitioned LD scores with a large model. With the 97
  columns of a baseline-LD-sized model ldsc_fast needs 1.4 times less CPU time, not 6, and
  half the memory.
* **Where it is largest:** large panels on several cores. With 3,202 people the LD scores
  of chromosome 22 take 39 s on four threads against 11 minutes (16 times faster).
* **Memory:** below the original's in every run; with wider windows the original's grows
  (0.26 to 0.53 GB) and ldsc_fast's stays at 0.13 GB.
* The MHC is not a special case: chromosome 6 has the ratio of the other chromosomes.

Tables: [docs/BENCHMARKS.md](docs/BENCHMARKS.md#time-and-memory-as-the-problem-grows).

</details>

<details>
<summary><b>How it is fast without changing the result</b></summary>

* The genotypes are decoded once, not into a Python bit array that is sliced for every SNP.
* **Exact mode:** in the LD score sums, one person is added to a whole row of SNP pairs at
  a time, with the running sums kept in processor registers. Every pair's sum still runs
  over the people in the original's order, one multiplication and one addition each, so
  wider registers and several threads give the same bits. This is as fast as that order of
  operations allows, and about the speed of an optimised BLAS.
* **Default mode:** a genotype is 0, 1 or 2, so the sum of products of two SNPs is a count.
  For a chunk of SNPs a small table holds, for every group of eight people and every subset
  of the group, the genotype sums of the chunk; the sums of one SNP against the whole chunk
  are then two table rows per group, added as bytes in 256-bit registers. The counts are
  exact integers; the correlation is formed from them.
* The window of SNPs slides without being copied.
* Tables are parsed once, with pandas' own number parser reproduced, and joined by lookups;
  a p-value that occurs many times is converted to a z-score once.
* The regressions are the original's: the same weighted least squares on the reference
  LAPACK's routines, the same block jackknife on the normal equations.

</details>

<details>
<summary><b>Limitations</b></summary>

* In scope is LD score regression from start to end: annotation files, LD scores, munging,
  heritability, partitioned heritability, genetic correlation, cell-type analysis.
* Out of scope, with the reason: the web application around the same functions (a service,
  not computation); the Python 2 version bulik/ldsc 1.0.1 as a second reference (compared
  on public data in docs/VALIDATION.md, not reproduced digit for digit).
* Identity is with the reference installation of the original. LD scores of other windows,
  panels or filters are other numbers in both programs.
* The log shows a Python error as `ErrorClass: message` without the stack lines.
* `sort_values` of the cell-type results follows NumPy's sort on x86-64 with AVX2; the
  order of rows with exactly equal p-values is that sort's.
* Memory: the genotypes of one chromosome at one byte per call
  (in exact mode, 0.97 GB at most on the panel used here, where the original needed 0.86 GB; the default mode keeps three bits per call and needed 0.68 GB).

</details>

## Upstream and licence

| | |
|---|---|
| Original | [CBIIT/ldsc](https://github.com/CBIIT/ldsc), branch `ldsc313`, commit `128f996`: the Python 3 version of [bulik/ldsc](https://github.com/bulik/ldsc) by Brendan Bulik-Sullivan and Hilary Finucane |
| Licence of the original | GPL-3.0 |
| What was ported | `ldsc.py`, `munge_sumstats.py`, `make_annot.py` and `ldscore/*.py`, operation for operation, from the source. Nothing was written from the papers alone |
| Other code followed | [fast_core](https://github.com/fast-genetics/fast_core) 0.6.0 for everything of NumPy, SciPy and pandas that the results rest on (notices in [THIRD_PARTY.md](THIRD_PARTY.md)) |
| Licence of ldsc_fast | GPL-3.0-or-later |

## More

* [AGENTS.md](AGENTS.md): the guide for scripts and AI agents, and for work on this repository
* [docs/VALIDATION.md](docs/VALIDATION.md): what was compared, on what, and how to repeat it
* [docs/BENCHMARKS.md](docs/BENCHMARKS.md): every timed run
* [docs/LDSC_NOTES.md](docs/LDSC_NOTES.md): the errors and oddities of the original
* [CONTRIBUTING.md](CONTRIBUTING.md): how to report a result that differs from the original, and how to contribute
* Issues are filed in [fast-genetics/skills](https://github.com/fast-genetics/skills/issues)

Written by Claude (Anthropic's AI model) under the direction of nickhir.

## How to cite

LD score regression is the work of Brendan Bulik-Sullivan, Hilary Finucane and colleagues.
Please cite the paper of each analysis you ran:

* `--l2` and `--h2`: Bulik-Sullivan BK, Loh PR, Finucane HK, et al. (2015a). [LD Score
  regression distinguishes confounding from polygenicity in genome-wide association
  studies](https://doi.org/10.1038/ng.3211). *Nature Genetics* 47:291-295.
* `--rg`: Bulik-Sullivan B, Finucane HK, Anttila V, et al. (2015b). [An atlas of genetic
  correlations across human diseases and traits](https://doi.org/10.1038/ng.3406). *Nature
  Genetics* 47:1236-1241.
* Partitioned heritability (`--h2` with `--overlap-annot`, `make-annot`): Finucane HK,
  Bulik-Sullivan B, Gusev A, et al. (2015). [Partitioning heritability by functional annotation
  using genome-wide association summary statistics](https://doi.org/10.1038/ng.3404). *Nature
  Genetics* 47:1228-1235.
* `--h2-cts`: Finucane HK, Reshef YA, Anttila V, et al. (2018). [Heritability enrichment of
  specifically expressed genes identifies disease-relevant tissues and cell
  types](https://doi.org/10.1038/s41588-018-0081-4). *Nature Genetics* 50:621-629.

A sentence to copy if you have used ldsc_fast:

**With `--exact`:**

> SNP heritability and genetic correlations were estimated by LD score regression ([Bulik-Sullivan et al., 2015a](https://doi.org/10.1038/ng.3211); [Bulik-Sullivan et al., 2015b](https://doi.org/10.1038/ng.3406)) using ldsc_fast v0.1.4, a reimplementation of ldsc (CBIIT/ldsc, commit 128f996) that, run with `--exact` as here, reproduces its output files exactly.

**Without `--exact` (the default mode):**

> SNP heritability and genetic correlations were estimated by LD score regression ([Bulik-Sullivan et al., 2015a](https://doi.org/10.1038/ng.3211); [Bulik-Sullivan et al., 2015b](https://doi.org/10.1038/ng.3406)) using ldsc_fast v0.1.4, a reimplementation of ldsc (CBIIT/ldsc, commit 128f996) that, in the default mode used here, gives the results of ldsc apart from five documented corrections of its errors, and computes LD from genotype counts, which can change LD scores only in their last digits.
