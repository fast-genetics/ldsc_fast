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

