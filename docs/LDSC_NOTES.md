# Notes on LDSC (CBIIT/ldsc, commit 128f996)

What was learned about the original while porting it: its errors, and behaviour that looks
odd and is reproduced. Everything refers to the branch `ldsc313` of
[CBIIT/ldsc](https://github.com/CBIIT/ldsc) at commit `128f996`, run with Python 3.13,
numpy 2.4.3, pandas 2.3.3 and scipy 1.15.0. `--exact` reproduces all of it. The organisation
does not file reports with the original's maintainers; this page is the report.

## Errors, corrected in the default mode

### 1. `--h2-cts` cannot run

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

Two places stop a table with more than one INFO column: a check that counts how often the
last column type occurs (`Found 2 different INFO columns`), and, behind it,
`dat[c].dtype` on what is then a data frame. The code after them handles several INFO
columns (it filters on their mean).

**Default mode:** both checks let INFO columns through. Checked against the original with
the two lines changed.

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
* **`--extract` and `--keep` with a repeated id.** The positions kept come from a join, and
  an id that is twice in the list shifts every position after it.
* **`--no-intercept` prints `1` and `0`, `--intercept-h2 1` prints `1.`:** an integer and a
  float through the same formatter.
* **`--per-allele`** names its columns `L2_S1`, `--pq-exp 1` names them `L2_S1.0`.
* **A missing `.sumstats.gz`** is reported as `'NoneType' object has no attribute 'dropna'`
  after a line on standard output that names the file: the reader catches the first error.
* **Messages on standard output only.** `RuntimeWarning: compression has no effect ...` and
  the counts of `--extract` and `--keep` are printed and not written to the log.
* **The p-values of the `--rg` summary table have four decimals.** The table at the end of a
  `--rg` log is printed with pandas' fixed format, so a p-value below 0.00005 reads
  `0.0000`. The Python 2 version (bulik/ldsc 1.0.1 with its pandas) printed the same column
  as `1.1056e-14`. The value is in the log above the table (`P: 1.1056e-14`) in both, and
  that line is the one to read. Reproduced in both modes.
* **A fit that the installation decides.** With numpy and scipy from pip the linear algebra
  is OpenBLAS, whose last digits depend on the processor; the reference installation uses
  the reference BLAS and LAPACK ([VALIDATION.md](VALIDATION.md)).
