# Notes on LDSC (CBIIT/ldsc, commit 128f996)

What was learned about the original while porting it: its errors, and behaviour that looks
odd and is reproduced. Everything refers to the branch `ldsc313` of
[CBIIT/ldsc](https://github.com/CBIIT/ldsc) at commit `128f996`, run with Python 3.13,
numpy 2.4.3, pandas 2.3.3 and scipy 1.15.0. `--exact` reproduces all of it.

## What is reported to LDSC's maintainers

Each error below has a line **Upstream:** that says whether it is reported as an issue in
CBIIT/ldsc, by the organisation's rule (`port-tool`, step 7, "Reporting an error to the
original"): an error is reported when it gives a wrong number or selection without a stop or
a telling warning on input reachable through documented options, or when a documented
feature cannot run at all. `report` means that it meets the rule and is not filed yet.

Checked on 14 December 2026: `128f996` is still the head of the branch `ldsc313`, and the
lines quoted below are unchanged there and on `main` (`1f09cf0`). The issues and pull
requests of CBIIT/ldsc and of bulik/ldsc, the version it was made from, were searched for
each error.

Reported on 15 December 2026: point 1 (CBIIT/ldsc#11) and point 3 (CBIIT/ldsc#12).

## Errors, corrected in the default mode

### 1. `--h2-cts` cannot run

**Upstream:** reported: <https://github.com/CBIIT/ldsc/issues/11> (15 December 2026). A documented analysis cannot run: every call of `--h2-cts` stops. No
issue or pull request of CBIIT/ldsc mentions it.

`ldscore/sumstats.py`, `cell_type_specific`:

```python
ref_ld_cts = np.array(pd.merge(keep_snps, ref_ld_cts_allsnps, on='SNP', how='left').loc[:,1:])
```

`.loc[:, 1:]` selects columns by name, and the columns have names, not numbers. pandas 2
stops with `TypeError: cannot do slice indexing on Index with these indexers [1] of type int`
at the first cell type, after the LD scores have been read. Every call of `--h2-cts` ends
this way.

**Default mode:** the columns after the first are taken by position (`.iloc`), as the line
was meant. Checked against the original with this one line changed.

### 2. `--rg` stops on the first SNP whose alleles do not match

**Upstream:** not reported: a stop whose message names the SNP, not a silent wrong result;
and already reported by others in bulik/ldsc, where the code is the same:
<https://github.com/bulik/ldsc/issues/226> and <https://github.com/bulik/ldsc/issues/137>.

`ldscore/sumstats.py`, `_read_other_sumstats`:

```python
alleles = loop.A1 + loop.A2 + loop.A1x + loop.A2x
loop = _select_and_log(loop, _filter_alleles(alleles), log, '{N} SNPs with valid alleles.')
loop['Z2'] = _align_alleles(loop.Z2, alleles)
```

The SNPs whose four alleles do not fit together are removed, and the log says how many
remain. `_align_alleles` is then given the alleles of all SNPs, the removed ones included,
and stops with `KeyError: 'Incompatible alleles in .sumstats files: ...'` on the first of
them. One such SNP ends the pair of traits. Files munged with `--merge-alleles` have none,
which is why this is rarely met.

**Default mode:** the removed SNPs are not looked at again. Checked against the original
with `alleles[_filter_alleles(alleles)]` in that call.

### 3. `munge_sumstats.py --info-list` stops

**Upstream:** reported: <https://github.com/CBIIT/ldsc/issues/12> (15 December 2026). A documented option cannot run for what it is for: every call with
more than one INFO column stops. No issue or pull request of CBIIT/ldsc or bulik/ldsc
mentions this error.

Two places stop a table with more than one INFO column: a check that counts how often the
last column type occurs (`Found 2 different INFO columns`), and, behind it,
`dat[c].dtype` on what is then a data frame. The code after them handles several INFO
columns (it filters on their mean).

**Default mode:** both checks let INFO columns through. Checked against the original with
the two lines changed.

### `munge_sumstats.py` removes the strongest SNPs of a very large study

**Upstream:** not reported: already reported by others in bulik/ldsc, where the code is the
same: <https://github.com/bulik/ldsc/issues/144> (open, with a proposed change that was not
merged) and <https://github.com/bulik/ldsc/issues/418>.

`munge_sumstats.py` reads one thing from a p-value: the size of the Z score
(`sqrt(chi2.isf(P, 1))`; the sign comes from the effect column). It is the only place where
LDSC reads a p-value; `ldsc.py` reads Z. Before that, `filter_pvals` keeps the rows with
`0 < P <= 1`. A table of a large study stores a p-value below the smallest double (4.9e-324,
|Z| above about 38) as text such as `3.98e-1006`, which every parser turns into 0. These
rows are removed, with a line in the log (`WARNING: n SNPs had P outside of (0,1]` and
`Removed n SNPs with out-of-bounds p-values`): the strongest associations of the study, and
only those. No p-value is 0, so the filter was written for mislabeled columns and not for
these rows.

* **How often.** In the public campaign, three of the four GWAS (LDL cholesterol,
  triglycerides, total cholesterol; 1.2 million people) lose 117, 179 and 143 SNPs this
  way; the fourth has none. The Python 2 version stops on the same three tables instead
  (`Columns ['P'] are expected to be numeric`).
* **What it changes.** `--h2` by default removes every SNP with a chi-square above
  `max(0.001 N, 80)` anyway, which for these studies is all of them. `--rg` has no such
  cut-off unless `--chisq-max` is given: there the strongest SNPs are missing from the
  regression because of how their p-value was stored, while SNPs just below the limit of a
  double (|Z| about 37) stay in. In the public campaign the genetic correlations of LDL
  cholesterol with triglycerides, total cholesterol and coronary artery disease are 0.2541,
  0.9373 and 0.2021 without these SNPs and 0.2844, 0.9539 and 0.2134 with them.

**Default mode:** a P that reads as 0 is looked up in the text of the table. If the text is
a positive number with an exponent (`3.98e-1006`), the SNP stays and |Z| is the root of
`ln 2 + ln Q(z) = ln p`, with `ln p` from the text and the tail `Q` of the normal
distribution from its asymptotic series, which is exact to a double above |Z| = 37. The log
has one more line (`Read n p-values below the smallest double (4.9e-324) from their text;
the original removes these SNPs.`). A P whose text is `0`, or negative, or above 1, is
removed as before: its text says nothing about its size. Nothing changes for a table
without such p-values. Checked against the original with the same rule added
([`validation/public/patch_tiny_p.py`](../validation/public/patch_tiny_p.py), where scipy
finds the root): the four public GWAS, 8 files, 0 different, their `--rg` log, and
[`tests/tiny_p.rs`](../tests/tiny_p.rs).

### The `--rg` log prints a small p-value as `0.0000`, and a very small one as `0.`

**Upstream:** not reported: cosmetic output. The value is printed in full on the line above
the table, except below the smallest double, where the input no longer holds it.

The table at the end of a `--rg` log is printed with pandas' fixed format of four decimals,
so a p-value below 0.00005 reads `0.0000`. The Python 2 version (bulik/ldsc 1.0.1 with its
pandas) printed the same column as `1.1056e-14`. The line above the table has the value
(`P: 1.1056e-14`), unless the Z score of the correlation is above 38: then the p-value is
below the smallest double and both places print zero (`P: 0.`).

**Default mode:** if a p-value of the table is below 0.0001, the column is printed with
four decimals for the values above and as `1.1056e-14` for those below. A p-value below the
smallest double is computed from its Z score through the logarithm (`P: 1.0033e-1018`), in
the line and in the table. Every other number of the log is the same. Checked against the
original with the same rule added (two calls of the bundled answer key and the `--rg` log
of the four public GWAS).

## Odd, reproduced in both modes

* **The two-step estimator is not the default of `--rg`.** `estimate_rg` sets it to 30 "if
  `args.intercept_h2 is None`", after it has turned `args.intercept_h2` into a list, which is
  never `None`. With `--rg` the two-step estimator is used only when `--two-step` is given;
  with `--h2` it is the default.
* **`--bfile` without `--l2`** computes LD scores all the same: the check
  `if args.l2 is None` compares a flag whose default is `False`.
* **`--h2` never checks the condition number of the LD scores.** It passes the column names
  to the check, not the columns. `--rg` does check.
* **`munge_sumstats.py`** runs most of its work inside a loop over the columns and returns in
  the first pass, so only the first column is checked for a repeated name.
* **`make_annot.py` writes more rows than the `.bim` file has** when two SNPs share a
  position (multi-allelic sites) inside an annotated region: it joins the SNPs with the
  annotated positions on the position alone, so each of the two SNPs gets a row per SNP at
  that position. The annotation file is then longer than the panel and no longer lines up
  with it; `--l2 --thin-annot` does not notice. Reproduced as it is. On panels with one SNP
  per position the files line up.
  **Upstream:** not reported: already reported by others in bulik/ldsc, where the code is the
  same (bulik/ldsc#126, #306 with the fix proposed in #307, and #493). A maintainer answered
  in #493 (November 2025) that every position in every input file is expected to be unique,
  so it is intended (decided by the maintainer of ldsc_fast, 15 December 2026).
* **`make_annot.py` and zero-width BED records** (start == end, as UCSC writes insertions).
  The original hands the work to bedtools (2.31.1 in the pinned image; 2.27.1 to 2.31.1 give
  the same files on 1,500 random cases), which treats these records differently from ordinary
  ones. Both modes of ldsc_fast do the same:
  * sort by start only, ties in the order of the file;
  * alone (or with `--nomerge`) a record (x, x) marks the SNPs at BP x and BP x + 1;
  * in the merge a zero-width record counts as (x - 1, x + 1): it joins an interval that ends
    at x or one base before it, and then extends it to x + 1; a cluster runs from the start of
    its first member to the largest end; inside an interval it changes nothing; two records one
    base apart ((5, 5) and (6, 6)) become one;
  * a zero-width record at 0 stops the original ("Unable to add record to tree"), at the
    intersection or, when it is the first of a merged cluster, at the merge; ldsc_fast stops
    with exit status 1 and says so, naming the BED file. Where such a record comes second in a
    cluster whose first member starts at 0 (the case `hand_Z0_not_first`) the pinned bedtools
    returns a file, and so does ldsc_fast; bedtools 2.27.1 stops there, which is not followed.
  `--windowsize` plays no part: it is used only with a gene set, where intervals are at least
  one base wide. ldsc_fast 0.1.0 to 0.1.2 marked no SNP for these records. Found in an
  independent review (fast-genetics/skills#71, item 3); expected values from the original:
  `validation/golden/make_zero_width.py`, test `tests/zero_width.rs`.
* **`--extract` and `--keep` with a repeated id.** The positions kept come from a join, and
  an id that is twice in the list shifts every position after it.
* **`--no-intercept` prints `1` and `0`, `--intercept-h2 1` prints `1.`:** an integer and a
  float through the same formatter.
* **`--per-allele`** names its columns `L2_S1`, `--pq-exp 1` names them `L2_S1.0`.
* **A missing `.sumstats.gz`** is reported as `'NoneType' object has no attribute 'dropna'`
  after a line on standard output that names the file: the reader catches the first error.
* **Messages on standard output only.** `RuntimeWarning: compression has no effect ...` and
  the counts of `--extract` and `--keep` are printed and not written to the log.
* **A fit that the installation decides.** With numpy and scipy from pip the linear algebra
  is OpenBLAS, whose last digits depend on the processor; the reference installation uses
  the reference BLAS and LAPACK ([VALIDATION.md](VALIDATION.md)).
