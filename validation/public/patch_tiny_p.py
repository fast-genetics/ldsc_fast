#!/usr/bin/env python3
"""The original with the two corrections of ldsc_fast's default mode that concern p-values,
to compare the two programs.

  patch_tiny_p.py ORIGINAL_DIR PATCHED_DIR      (the directory with ldsc.py)

munge_sumstats.py: a p-value such as 3.98e-1006 is read as 0 and the SNP removed
(filter_pvals). The patched script reads the text of the P column a second time, gives such
a SNP the base-10 logarithm of its p-value (a negative number) in place of 0, lets it through
the filter, and takes |Z| from the logarithm: the root of ln 2 + ln Phi(-z) = ln p, found
with scipy (brentq on log_ndtr), which is another route than the series ldsc_fast uses. A P
that is 0 in the text, or negative, is removed as before.

ldsc.py --rg: a p-value below 0.0001 is printed in full in the summary table, and one below
the smallest double is computed from its Z score (log_ndtr) where the original prints 0."""
import sys
import os, shutil
src, dst = sys.argv[1:3]
shutil.copytree(src, dst, ignore=shutil.ignore_patterns(".git"))
def patch(old, new):
    global t
    assert t.count(old) == 1, old
    t = t.replace(old, new)

t = open(os.path.join(src, "ldscore/regressions.py")).read()
patch("s = lambda x: remove_brackets(str(np.matrix(x)))\n", '''s = lambda x: remove_brackets(str(np.matrix(x)))
def small_p(z, p):
    z, p = float(np.asarray(z).ravel()[0]), float(np.asarray(p).ravel()[0])
    if p != p: return 'NaN'
    if not (p < 1e-4): return '%.4f' % p
    if p > 0: return '%.4e' % p
    from scipy.special import log_ndtr
    l = (np.log(2) + log_ndtr(-abs(z))) / np.log(10)
    e = np.floor(l); m = '%.4f' % 10 ** (l - e)
    if m.startswith('10'): e += 1; m = '1.0000'
    return '%se-%02d' % (m, -e)
''')
patch("            out.append('P: ' + s(self.p))\n", "            out.append('P: ' + (small_p(self.z, self.p) if float(np.asarray(self.p).ravel()[0]) == 0 else s(self.p)))\n")
open(os.path.join(dst, "ldscore/regressions.py"), "w").write(t)
t = open(os.path.join(src, "ldscore/sumstats.py")).read()
patch("    x['p'] = list(map(t('p'), RG))\n", '''    x['p'] = list(map(t('p'), RG))
    num = lambda v: not isinstance(v, str)
    if any(num(v) and float(np.asarray(v).ravel()[0]) < 1e-4 for v in x['p']):
        x['p'] = [reg.small_p(getattr(o, 'z'), getattr(o, 'p')) if num(getattr(o, 'p', 'NA')) else 'NA' for o in RG]
''')
open(os.path.join(dst, "ldscore/sumstats.py"), "w").write(t)
t = open(os.path.join(src, "munge_sumstats.py")).read()
patch("def filter_pvals(P, log, args):", '''TINY = {'text': None, 'col': None, 'n': 0}
def tiny_log10(s):
    s = s.lower()
    if 'e' not in s: return None
    m, e = s.split('e', 1)
    try: m, e = float(m), int(e)
    except ValueError: return None
    if not (m > 0 and np.isfinite(m)): return None
    l = np.log10(m) + e
    return l if l < -300 else None
def z_of_log10_p(l):
    from scipy.special import log_ndtr
    from scipy.optimize import brentq
    return brentq(lambda z: np.log(2) + log_ndtr(-z) - l * np.log(10), 30, 1e5, xtol=1e-12, rtol=1e-15)

def filter_pvals(P, log, args):''')
patch("    ii = (P > 0) & (P <= 1)\n", "    ii = ((P > 0) & (P <= 1)) | (P < 0)\n")
patch("        tot_snps += len(dat)\n", '''        tot_snps += len(dat)
        pc = TINY['col']
        if pc in dat.columns and dat[pc].dtype == np.float64:
            dat.loc[dat[pc] < 0, pc] = 2.0
            for r in dat.index[(dat[pc] == 0).values]:
                l = tiny_log10(TINY['text'][r])
                if l is not None:
                    dat.loc[r, pc] = l
                    TINY['n'] += 1
''')
patch("    msg += 'Removed {N} SNPs with out-of-bounds p-values.\\n'.format(\n        N=drops['P'])\n", '''    msg += 'Removed {N} SNPs with out-of-bounds p-values.\\n'.format(
        N=drops['P'])
    if TINY['n'] > 0:
        msg += 'Read {N} p-values below the smallest double (4.9e-324) from their text; the original removes these SNPs.\\n'.format(N=TINY['n'])
''')
patch("    return np.sqrt(chi2.isf(P, 1))\n", '''    P = np.asarray(P, dtype=float)
    z = np.sqrt(chi2.isf(np.where(P < 0, 1.0, P), 1))
    for i in np.nonzero(P < 0)[0]: z[i] = z_of_log10_p(P[i])
    return z
''')
patch("            dat = parse_dat(dat_gen, cname_translation, merge_alleles, log, args)\n", '''            TINY['col'] = [k for k, v in cname_translation.items() if v == 'P'][0]
            TINY['text'] = pd.read_csv(args.sumstats, sep=r'\\s+', header=0, compression=compression, usecols=[TINY['col']],
                                       dtype=str, keep_default_na=False)[TINY['col']].values
            dat = parse_dat(dat_gen, cname_translation, merge_alleles, log, args)
''')
open(os.path.join(dst, "munge_sumstats.py"), "w").write(t)
