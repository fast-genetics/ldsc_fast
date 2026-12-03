# Third-party code

ldsc_fast is licensed GPL-3.0-or-later (LICENSE). It follows the code of the projects below.

## LDSC

`src/ldscore.rs`, `src/l2.rs`, `src/jackknife.rs`, `src/regress.rs`, `src/sumstats.rs`,
`src/munge.rs`, `src/annot.rs`, `src/args.rs` and `src/log.rs` follow, operation for
operation, `ldsc.py`, `munge_sumstats.py`, `make_annot.py` and `ldscore/*.py` of
[CBIIT/ldsc](https://github.com/CBIIT/ldsc) (branch `ldsc313`, commit `128f996`), the
Python 3 version of [bulik/ldsc](https://github.com/bulik/ldsc):

    (c) 2014-2019 Brendan Bulik-Sullivan and Hilary Finucane
    Broad Institute of MIT and Harvard / MIT Department of Mathematics
    GNU General Public License v3

The messages of the log are the original's. Cite the authors' papers for the method
(README, "Upstream and licence").

## bedtools

`src/annot.rs` does what `make_annot.py` asks of bedtools through pybedtools (`sort`,
`merge`, `intersect` on half-open intervals). No code of bedtools (MIT, Aaron Quinlan and
contributors) was used; its documented behaviour was followed.

## fast_core

Everything of NumPy, SciPy and pandas that the results rest on comes from
[fast_core](https://github.com/fast-genetics/fast_core) (GPL-3.0-or-later): `fast_numpy`
(the order of summation, statistics, the text of numbers and arrays, `lstsq`, `solve` and
the singular values on the reference LAPACK 3.11.0), `fast_scipy` (the chi-square, normal
and t functions), `fast_pandas` (`read_csv`, statistics, printed frames). It lists its own
sources: NumPy, SciPy, pandas (BSD-3-Clause), the reference BLAS and LAPACK (modified BSD),
Cephes, cdflib, glibc.
