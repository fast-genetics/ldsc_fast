# Benchmarks: ldsc against ldsc_fast

Every timed run of the public campaign of [VALIDATION.md](VALIDATION.md): the original
(CBIIT/ldsc at `128f996`) in two installations, `ldsc_fast --exact` and `ldsc_fast`. The
outputs of these same runs are the ones compared there.

**Two installations of the original.** *pip* is what `pip install -r requirements.txt`
gives: numpy and scipy on OpenBLAS 0.3.31, run on one thread (`OPENBLAS_NUM_THREADS=1`).
It is what most people run, and **the speed-ups quoted for ldsc_fast are against it**.
*Reference BLAS* is the installation whose output is the answer key (numpy and scipy from
conda-forge on the netlib BLAS and LAPACK): its matrix product is about four times slower,
so against it every ratio of the LD scores is four times larger. Both columns are given.

## How it was measured

* **Machine:** a virtual machine with 4 cores of an Intel Xeon Platinum 8358 (2.6 GHz) and
  15.6 GB of memory, Ubuntu 22.04. **Storage:** inputs and outputs on a network share (CIFS).
* **What is recorded:** for every run the CPU time (user plus system, of the program and
  everything it starts), the wall time and the peak memory, by `/usr/bin/time`, and samples
  of CPU and memory over the run ([`validation/sampled.py`](../validation/sampled.py)).
  The totals of every run are in [`results/runs.tsv`](results/runs.tsv).
* **CPU time and wall time.** CPU time is compared with every program on one thread
  (`RAYON_NUM_THREADS=1` for ldsc_fast), so that the columns measure the same thing. Wall
  time is what a user waits: there the original still has one thread, because it has no
  option for more, and `ldsc_fast --l2` is given the four cores of the machine. Wall time
  also counts reading from and writing to the share.
* **LD scores were timed twice.** *One run at a time* on the idle machine: the pip
  installation, `ldsc_fast --exact` and `ldsc_fast` on one thread, and `ldsc_fast` on four
  threads. These are the figures quoted in the README. *Three runs at a time*, each on its
  own core: the same programs on one thread and the reference installation, which takes
  4.5 hours and was not run again. Three runs at once share the memory of the machine, so
  the CPU times of that table differ by up to a tenth from the first (the pip installation
  is slower there, ldsc_fast a little faster).
* **Four threads give 1.5 times the speed of one**, not four: reading the genotypes and
  writing the compressed output run on one thread and are a large part of a run that is
  this short. The CPU time rises from 595 to 684 s.
* **Everything else** ran one run at a time, on one thread.
* **Thread count does not change the result:** the outputs on one and on four threads are
  the same files.

## When the gain is worth having

* **LD scores are where the time is.** A genome takes the original an hour on this panel
  of 633 people (4.5 hours on the reference BLAS), on one core, and the time grows with the
  number of people and of annotations. ldsc_fast takes 10 minutes on one thread and 7
  minutes on four.
* **Partitioned LD scores with a large model gain little per core.** With 97 annotation
  columns the default mode needs 1.4 times less CPU time than the original, against 6 to 7
  times with one column ([Time and memory as the problem grows](#time-and-memory-as-the-problem-grows)).
* **The gain grows with the panel and with the window:** 9 times less CPU time with 2,000
  people, 10 times with 5 Mb windows.
* **A single heritability or genetic correlation** takes the original seconds to a minute.
  ldsc_fast is faster there too, but nobody waits for it; the gain is one file to install.
* **Exact mode against default mode:** they differ only in how the correlation of two SNPs
  is computed. `--exact` adds one product per person in the original's order; that order
  fixes the speed, which is that of an optimised BLAS (the CPU time of the pip
  installation). The default mode counts genotype pairs and needs 6.0 times less CPU time
  than the pip installation; on the 11.3 million SNPs of this campaign the two modes wrote the same
  files. Use `--exact` if the file must be the original's whatever the panel.
* **Munging, heritability, genetic correlation:** no linear algebra to speak of, so the two
  installations of the original take the same time; the gain (1.8 to 4.8 times) is in
  reading, joining and writing tables.

## Results

CPU seconds are sums over the runs of a row. "Times less" is the CPU time of the original
divided by that of the row.


LD scores, 22 chromosomes, three runs at a time (each on its own core): 22 runs

| Program | CPU s | times less than pip | times less than reference | wall s | largest peak GB |
|---|---:|---:|---:|---:|---:|
| ldsc, reference BLAS | 16,377 | 0.2 | 1.0 | 16,598 | 0.83 |
| ldsc, pip (OpenBLAS) | 3,823 | 1.0 | 4.3 | 3,910 | 0.86 |
| ldsc_fast --exact | 3,405 | 1.1 | 4.8 | 3,550 | 0.97 |
| ldsc_fast | 552 | 6.9 | 29.7 | 618 | 0.68 |

LD scores, 22 chromosomes, one run at a time

| Program | threads | wall s | times faster than pip | CPU s | times less than pip | largest peak GB |
|---|---:|---:|---:|---:|---:|---:|
| ldsc, pip (OpenBLAS) | 1 | 3,592 | 1.0 | 3,545 | 1.0 | 0.86 |
| ldsc_fast --exact | 1 | 3,450 | 1.0 | 3,410 | 1.0 | 0.97 |
| ldsc_fast | 1 | 628 | 5.7 | 595 | 6.0 | 0.68 |
| ldsc_fast | 4 | 410 | 8.8 | 684 | 5.2 | 0.68 |

munge_sumstats, four GWAS: 4 runs

| Program | CPU s | times less than pip | times less than reference | wall s | largest peak GB |
|---|---:|---:|---:|---:|---:|
| ldsc, reference BLAS | 72.0 | 1.0 | 1.0 | 78.4 | 0.66 |
| ldsc, pip (OpenBLAS) | 70.1 | 1.0 | 1.0 | 72.4 | 0.66 |
| ldsc_fast --exact | 14.4 | 4.8 | 5.0 | 16.2 | 0.60 |
| ldsc_fast | 14.5 | 4.8 | 5.0 | 16.2 | 0.60 |

--h2, four traits in four variants: 16 runs

| Program | CPU s | times less than pip | times less than reference | wall s | largest peak GB |
|---|---:|---:|---:|---:|---:|
| ldsc, reference BLAS | 124 | 0.9 | 1.0 | 154 | 0.61 |
| ldsc, pip (OpenBLAS) | 115 | 1.0 | 1.1 | 134 | 0.62 |
| ldsc_fast --exact | 48.7 | 2.4 | 2.5 | 67.7 | 0.54 |
| ldsc_fast | 48.7 | 2.4 | 2.5 | 70.0 | 0.54 |

--rg, four traits, five calls: 5 runs

| Program | CPU s | times less than pip | times less than reference | wall s | largest peak GB |
|---|---:|---:|---:|---:|---:|
| ldsc, reference BLAS | 79.5 | 1.0 | 1.0 | 90.9 | 0.75 |
| ldsc, pip (OpenBLAS) | 79.8 | 1.0 | 1.0 | 86.3 | 0.79 |
| ldsc_fast --exact | 44.2 | 1.8 | 1.8 | 51.2 | 0.86 |
| ldsc_fast | 44.4 | 1.8 | 1.8 | 52.9 | 0.87 |

LD scores with three annotations, chromosomes 20 to 22: 3 runs

| Program | CPU s | times less than pip | times less than reference | wall s | largest peak GB |
|---|---:|---:|---:|---:|---:|
| ldsc, reference BLAS | 848 | 0.2 | 1.0 | 856 | 0.37 |
| ldsc, pip (OpenBLAS) | 192 | 1.0 | 4.4 | 201 | 0.38 |
| ldsc_fast --exact | 181 | 1.1 | 4.7 | 185 | 0.30 |
| ldsc_fast | 34.5 | 5.6 | 24.5 | 41.0 | 0.20 |

partitioned --h2 with --overlap-annot, four traits: 4 runs

| Program | CPU s | times less than pip | times less than reference | wall s | largest peak GB |
|---|---:|---:|---:|---:|---:|
| ldsc, reference BLAS | 36.4 | 1.0 | 1.0 | 47.1 | 0.66 |
| ldsc, pip (OpenBLAS) | 36.5 | 1.0 | 1.0 | 43.0 | 0.65 |
| ldsc_fast --exact | 19.4 | 1.9 | 1.9 | 25.1 | 0.59 |
| ldsc_fast | 19.2 | 1.9 | 1.9 | 25.2 | 0.60 |

--h2-cts, two traits (the original with its line corrected): 2 runs

| Program | CPU s | times less than pip | times less than reference | wall s | largest peak GB |
|---|---:|---:|---:|---:|---:|
| ldsc, reference BLAS | 30.0 |  | 1.0 | 41.6 | 0.77 |
| ldsc_fast | 16.7 |  | 1.8 | 23.7 | 0.52 |

make_annot, chromosomes 20 to 22, two BED files: 6 runs

| Program | CPU s | times less than pip | times less than reference | wall s | largest peak GB |
|---|---:|---:|---:|---:|---:|
| ldsc, reference BLAS | 15.9 |  | 1.0 | 19.5 | 0.20 |
| ldsc_fast | 0.7 |  | 23.7 | 1.7 | 0.06 |

LD scores by chromosome, CPU seconds:

| chr | reference | pip | --exact | default | peak GB, pip | peak GB, default |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1,176 | 282 | 255 | 40 | 0.83 | 0.65 |
| 2 | 1,241 | 294 | 256 | 46 | 0.86 | 0.68 |
| 3 | 1,092 | 259 | 234 | 35 | 0.74 | 0.58 |
| 4 | 1,154 | 271 | 243 | 40 | 0.75 | 0.58 |
| 5 | 972 | 231 | 206 | 34 | 0.69 | 0.53 |
| 6 | 1,237 | 289 | 249 | 40 | 0.76 | 0.55 |
| 7 | 975 | 226 | 201 | 35 | 0.65 | 0.49 |
| 8 | 904 | 217 | 191 | 30 | 0.60 | 0.45 |
| 9 | 721 | 168 | 147 | 25 | 0.52 | 0.36 |
| 10 | 853 | 199 | 175 | 28 | 0.58 | 0.43 |
| 11 | 776 | 184 | 165 | 26 | 0.56 | 0.41 |
| 12 | 760 | 180 | 161 | 26 | 0.55 | 0.41 |
| 13 | 586 | 139 | 128 | 20 | 0.45 | 0.30 |
| 14 | 510 | 123 | 111 | 18 | 0.45 | 0.27 |
| 15 | 446 | 108 | 92 | 17 | 0.41 | 0.24 |
| 16 | 570 | 135 | 118 | 18 | 0.44 | 0.26 |
| 17 | 431 | 104 | 92 | 15 | 0.42 | 0.24 |
| 18 | 452 | 107 | 98 | 15 | 0.39 | 0.23 |
| 19 | 539 | 108 | 100 | 15 | 0.40 | 0.21 |
| 20 | 425 | 86 | 79 | 12 | 0.35 | 0.19 |
| 21 | 283 | 56 | 47 | 8 | 0.30 | 0.12 |
| 22 | 273 | 58 | 56 | 9 | 0.32 | 0.13 |

## Time and memory as the problem grows

Chromosome 22, one run at a time on the idle machine, the original as the pip installation
on one thread, `ldsc_fast` 0.1.2 in the default mode. CPU times are for one thread each.
LD scores of the two programs: 14 of 14 configurations the same file. The runs and the tables:
[`validation/bench/scaling.sh`](../validation/bench/scaling.sh),
[`collect_scaling.py`](../validation/bench/collect_scaling.py),
[`results/scaling.tsv`](results/scaling.tsv).

**More people.** The first n people of the whole 1000 Genomes panel (3,202 people of all
populations; the number of SNPs above the frequency limit changes with the sample), 1 Mb
windows. The gain grows with the panel, and so does what four threads add: with 3,202
people `ldsc_fast` takes 39 s on four threads where the original takes 11 minutes.

| People | SNPs | ldsc CPU s | ldsc_fast CPU s | times less | ldsc_fast wall s, 4 threads | times faster than ldsc | ldsc peak GB | ldsc_fast peak GB |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 250 | 174,120 | 32 | 6 | 5.7 | 7 | 5.2 | 0.44 | 0.33 |
| 500 | 180,100 | 62 | 9 | 7.2 | 10 | 6.9 | 0.48 | 0.35 |
| 1,000 | 191,733 | 148 | 17 | 8.8 | 13 | 11.9 | 0.51 | 0.38 |
| 2,000 | 243,774 | 418 | 47 | 8.9 | 26 | 16.0 | 0.68 | 0.49 |
| 3,202 | 241,330 | 646 | 86 | 7.5 | 39 | 16.5 | 0.94 | 0.59 |

**Wider windows.** The European panel (633 people). The original's time and memory grow
with the window; the memory of `ldsc_fast` does not.

| Window, kb | SNPs | ldsc CPU s | ldsc_fast CPU s | times less | ldsc peak GB | ldsc_fast peak GB |
|---:|---:|---:|---:|---:|---:|---:|
| 250 | 171,325 | 23 | 5 | 4.9 | 0.26 | 0.13 |
| 500 | 171,325 | 34 | 6 | 5.5 | 0.30 | 0.13 |
| 1,000 | 171,325 | 59 | 9 | 6.5 | 0.32 | 0.13 |
| 2,000 | 171,325 | 121 | 14 | 8.8 | 0.37 | 0.13 |
| 5,000 | 171,325 | 279 | 28 | 10.2 | 0.53 | 0.13 |

**More annotations: the hard case.** The European panel, 1 Mb windows, k annotation columns
(the first holds every SNP, the others a random tenth each). **With many annotations the
gain is small:** 1.4 times less CPU time with 97 columns, the size of the baseline-LD
model. The time then goes into the sums over annotations, which the original does as a
matrix product in an optimised BLAS and `ldsc_fast` as plain sums; the pair counting that
makes the plain LD scores fast does not help there. Memory is about half the original's.
For partitioned LD scores with a large model, expect about the original's speed per core
(runs with annotations were not timed on several threads).

| Annotations | SNPs | ldsc CPU s | ldsc_fast CPU s | times less | ldsc peak GB | ldsc_fast peak GB |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 171,325 | 60 | 9 | 6.7 | 0.32 | 0.13 |
| 10 | 171,325 | 64 | 15 | 4.4 | 0.39 | 0.19 |
| 50 | 171,325 | 85 | 47 | 1.8 | 0.96 | 0.54 |
| 97 | 171,325 | 118 | 86 | 1.4 | 1.75 | 0.95 |

**Named regions.** Chromosome 6, which holds the MHC, is not a special case for either
program: LD scores are sums over a window of fixed width, so long-range LD costs nothing
extra. In the campaign above it took the original 272 s of CPU time and `ldsc_fast` 43 s
(28 s of wall time on four threads), the same ratio as the other chromosomes.
