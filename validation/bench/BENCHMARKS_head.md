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
* **CPU time is what is compared.** Wall time also counts waiting for the share and depends
  on how many cores a program is given. The original uses one core and has no option for
  more; ldsc_fast was run on one thread here (`RAYON_NUM_THREADS=1`), so that the
  columns measure the same thing. With all four cores the wall time of `ldsc_fast --l2`
  drops further (chromosome 22: 7 s against 12 s on one thread and 59 s for the original;
  the CPU time rises from 9 to 11 s).
* **Runs at once:** the LD score runs without annotations three chromosomes at a time, each
  on its own core; everything else one run at a time.
* **Thread count does not change the result:** the outputs on one and on four threads are
  the same files.

## When the gain is worth having

* **LD scores are where the time is.** A genome takes the original an hour of CPU time on
  this panel of 633 people (4.5 hours on the reference BLAS), on one core, and the time
  grows with the number of people and of annotations. ldsc_fast takes 9 minutes of CPU
  time and spreads them over the cores.
* **A single heritability or genetic correlation** takes the original seconds to a minute.
  ldsc_fast is faster there too, but nobody waits for it; the gain is one file to install.
* **Exact mode against default mode:** they differ only in how the correlation of two SNPs
  is computed. `--exact` adds one product per person in the original's order; that order
  fixes the speed, which is that of an optimised BLAS (1.1 times less CPU time than the pip
  installation). The default mode counts genotype pairs and is 6.9 times faster than the
  pip installation; on the 11.3 million SNPs of this campaign the two modes wrote the same
  files. Use `--exact` if the file must be the original's whatever the panel.
* **Munging, heritability, genetic correlation:** no linear algebra to speak of, so the two
  installations of the original take the same time; the gain (1.8 to 4.8 times) is in
  reading, joining and writing tables.

## Results

CPU seconds are sums over the runs of a row. "Times less" is the CPU time of the original
divided by that of the row.

