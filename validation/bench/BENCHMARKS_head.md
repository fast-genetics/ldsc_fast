# Benchmarks: ldsc against ldsc_fast

Every timed run of the public campaign of [VALIDATION.md](VALIDATION.md): the original
(CBIIT/ldsc at `128f996`, reference installation), `ldsc_fast --exact` and `ldsc_fast`.
The outputs of these same runs are the ones compared there.

## How it was measured

* **Machine:** a virtual machine with 4 cores of an Intel Xeon Platinum 8358 (2.6 GHz) and
  15.6 GB of memory, Ubuntu 22.04. **Storage:** inputs and outputs on a network share (CIFS).
* **What is recorded:** for every run the CPU time (user plus system, of the program and
  everything it starts), the wall time and the peak memory, by `/usr/bin/time`, and samples
  of CPU and memory over the run ([`validation/sampled.py`](../validation/sampled.py)).
  The totals of every run are in [`results/runs.tsv`](results/runs.tsv).
* **CPU time is what is compared.** Wall time also counts waiting for the share and depends
  on how many cores a program is given. The original uses one core and has no option for
  more; ldsc_fast was run on one thread here (`RAYON_NUM_THREADS=1`), so that the two
  columns measure the same thing. With all four cores the wall time of `ldsc_fast --l2`
  drops further (chromosome 22: 13 s against 38 s on one thread; the CPU time stays the same).
* **Runs at once:** the LD score runs of the original and of `--exact` three chromosomes at
  a time, each on its own core; everything else one run at a time.
* **Thread count does not change the result:** the outputs on one and on four threads are
  the same files.

## When the gain is worth having

* **LD scores are where the time is.** A genome takes the original 4.5 hours of CPU time on
  this panel of 633 people, and the time grows with the number of people and of annotations.
  That is where ldsc_fast saves most.
* **A single heritability or genetic correlation** takes the original seconds to a minute.
  ldsc_fast is faster there too, but nobody waits for it; the gain is one file to install.
* **Exact mode against default mode:** they differ only in how the correlation of two SNPs
  is computed. If the LD scores must be the original's to the last byte of the file, use
  `--exact`; on the 11.3 million SNPs of this campaign the two modes wrote the same files.

