Reference settings for 17 December 2026

Use the /opt/ref installation from ldsc_original.def in its Docker base (no pip comparator), x86-64 AMD EPYC 9V74, Netlib, Python 3.13.18, bedtools 2.31.1, LC_ALL=C.UTF-8, OMP_NUM_THREADS=RAYON_NUM_THREADS=1, PYTHONHASHSEED=23 and the recipe's AVX512 exclusions.

Compare the exit, every file by name and byte (gzip payload, including text numbers without rounding), logs excluding clock lines and Python stack frames but including the exception, and argument rejection text after the program prefix. Other stderr (Python warnings, stack, progress and duplicate diagnostics) is outside the advertised output. Count stdout separately as an additional check including console-only messages, excluding the same clock and stack lines. Retain the original counts even if a check is mistaken. Compare default against both exact and reference. No numeric tolerance.
