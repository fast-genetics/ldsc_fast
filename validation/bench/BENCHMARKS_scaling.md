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
