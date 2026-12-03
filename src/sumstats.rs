// SPDX-License-Identifier: GPL-3.0-or-later
// Part of ldsc_fast (https://github.com/fast-genetics/ldsc_fast). See LICENSE and THIRD_PARTY.md.
//! `ldscore/sumstats.py` and `ldscore/parse.py` of the original: reading summary statistics
//! and LD scores, merging them, and the drivers of `--h2`, `--rg` and `--h2-cts`.
use crate::args::{Args, Val};
use crate::jackknife::Mat;
use crate::l2::{key, write_text, Key};
use crate::log::Logger;
use crate::regress::{self, LdReg, Rg};
use crate::tbl::{parse_table, read_bytes, read_table, Col, ReadOpts, Table};
use crate::{chain, PyResult};
use fast_numpy::reduce::{pairwise_by, pairwise_sum, sum_rows};
use fast_numpy::text::{exponential, repr_float};
use std::collections::HashMap;

const N_CHR: usize = 22;

fn splitp(s: &str) -> Vec<String> { s.split(',').map(|x| x.to_string()).collect() }
pub fn sub_chr(s: &str, chrom: &str) -> String { let mut s = s.to_string(); if !s.contains('@') { s.push('@'); } s.replace('@', chrom) }

/// `glob.glob(prefix + '.*')` is not empty.
fn any_file_with_prefix(prefix: &str) -> bool {
    let p = std::path::Path::new(prefix);
    let dir = match p.parent() { Some(d) if !d.as_os_str().is_empty() => d.to_path_buf(), _ => std::path::PathBuf::from(".") };
    let base = format!("{}.", p.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default());
    match std::fs::read_dir(dir) { Ok(rd) => rd.flatten().any(|e| { let n = e.file_name().to_string_lossy().to_string(); n.starts_with(&base) && n.len() > base.len() && !n[base.len()..].starts_with('.') || n.starts_with(&base) && n.len() > base.len() }), Err(_) => false }
}
fn get_present_chrs(fh: &str, num: usize) -> Vec<usize> { (1..num).filter(|c| any_file_with_prefix(&sub_chr(fh, &c.to_string()))).collect() }
fn readable(p: &str) -> bool { std::fs::File::open(p).is_ok() }
/// `which_compression(fh)`: the suffix to add and whether pandas is told of a compression.
fn which_compression(fh: &str) -> PyResult<(&'static str, bool)> {
    if readable(&format!("{fh}.bz2")) { Ok((".bz2", true)) } else if readable(&format!("{fh}.gz")) { Ok((".gz", true)) } else if readable(fh) { Ok(("", false)) }
    else { Err(format!("OSError: Could not open {fh}[./gz/bz2]")) }
}

/// What `parse.read_csv` of the original gives back: the table, or, for a .gz file that could
/// not be read, None (the file could not be opened) or a text (pandas failed), after printing
/// a line; the callers then fail on whatever they do next with it.
pub enum Read { Table(Table), NoneValue, Text }
fn ps_read_csv(fh: &str, o: &ReadOpts, compression_given: bool) -> PyResult<Read> {
    if fh.ends_with(".gz") {
        let bytes = match read_bytes(fh) { Ok(b) => b, Err(e) => { println!("An error occurred while reading the file {fh}: [Errno {}] {}: '{fh}'", e.raw_os_error().unwrap_or(2), crate::log::os_text(&e)); return Ok(Read::NoneValue); } };
        match parse_table(&bytes, o) {
            Ok(t) => { if compression_given { println!("RuntimeWarning: compression has no effect when passing a non-binary object as input for file {fh}"); } Ok(Read::Table(t)) }
            Err(e) => { println!("An error occurred while reading the file {fh} with pandas: {}", e.split_once(": ").map(|x| x.1).unwrap_or(&e)); Ok(Read::Text) }
        }
    } else { Ok(Read::Table(read_table(fh, o)?)) }
}
fn expect_table(r: Read, what_fails: &str) -> PyResult<Table> {
    match r { Read::Table(t) => Ok(t), Read::NoneValue => Err(format!("AttributeError: 'NoneType' object has no attribute '{what_fails}'")), Read::Text => Err(format!("AttributeError: 'str' object has no attribute '{what_fails}'")) }
}

fn na() -> Vec<String> { vec![".".to_string()] }

/// `parse.sumstats(fh, alleles, dropna)`.
fn ps_sumstats(fh: &str, alleles: bool, dropna: bool) -> PyResult<Table> {
    let mut usecols = vec!["SNP".to_string(), "Z".into(), "N".into()];
    if alleles { usecols.push("A1".into()); usecols.push("A2".into()); }
    let o = ReadOpts { header: true, usecols: Some(usecols), na_values: na(), as_str: vec!["SNP".into(), "A1".into(), "A2".into()], as_float: vec!["Z".into(), "N".into()], ..Default::default() };
    let r = ps_read_csv(fh, &o, fh.ends_with("gz") || fh.ends_with("bz2")).map_err(|e| if e.starts_with("ValueError: ") || e.starts_with("AttributeError: ") { format!("ValueError: Improperly formatted sumstats file: ('{}',)", e.split_once(": ").unwrap().1) } else { e })?;
    let x = expect_table(r, "dropna")?;
    if dropna { let keep: Vec<usize> = (0..x.nrow()).filter(|&i| x.cols.iter().all(|c| !c.is_na(i))).collect(); return Ok(x.into_rows(&keep)); }
    Ok(x)
}

fn drop_duplicates(t: Table, col: &str) -> Table {
    let keep: Vec<usize> = {
        let c = t.col(col);
        let mut seen: crate::l2::FxSet<crate::l2::KeyRef> = Default::default();
        seen.reserve(t.nrow());
        (0..t.nrow()).filter(|&i| seen.insert(crate::l2::key_ref(c, i))).collect()
    };
    if keep.len() == t.nrow() { return t; }                 // nothing to drop: the table as it is
    t.take(&keep)
}

/// `_read_sumstats(args, log, fh, alleles, dropna)`.
fn read_sumstats(log: &mut Logger, fh: &str, alleles: bool, dropna: bool) -> PyResult<Table> {
    log.log(&format!("Reading summary statistics from {fh} ..."));
    let s = ps_sumstats(fh, alleles, dropna)?;
    log.log(&format!("Read summary statistics for {} SNPs.", s.nrow()));
    let m = s.nrow();
    let s = drop_duplicates(s, "SNP");
    if m > s.nrow() { log.log(&format!("Dropped {} SNPs with duplicated rs numbers.", m - s.nrow())); }
    Ok(s)
}

/// `parse.ldscore(fh, num)`: one fileset, split by chromosome (`num` given) or not.
fn ps_ldscore(fh: &str, num: Option<usize>) -> PyResult<Table> {
    let suffix = ".l2.ldscore.gz";
    let o = ReadOpts { header: true, na_values: na(), ..Default::default() };
    let parse = |path: &str, comp: bool| -> PyResult<Table> {
        let mut x = expect_table(ps_read_csv(path, &o, comp)?, "columns")?;
        if x.pos("MAF").is_some() && x.pos("CM").is_some() { x.drop("MAF"); x.drop("CM"); }
        Ok(x)
    };
    let mut x = match num {
        Some(num) => {
            let chrs = get_present_chrs(fh, num + 1);
            if chrs.is_empty() { return Err("IndexError: list index out of range".into()); }
            let first_fh = format!("{}{suffix}", sub_chr(fh, &chrs[0].to_string()));
            let (s, comp) = which_compression(&first_fh)?;
            let mut all: Option<Table> = None;
            for c in chrs {
                let t = parse(&format!("{}{suffix}{s}", sub_chr(fh, &c.to_string())), comp)?;
                all = Some(match all { None => t, Some(a) => concat_rows(a, t)? });
            }
            all.unwrap()
        }
        None => { let (s, comp) = which_compression(&format!("{fh}{suffix}"))?; parse(&format!("{fh}{suffix}{s}"), comp)? }
    };
    // sort_values(by=['CHR', 'BP']): a stable sort on the two keys
    let (chr, bp) = (x.pos("CHR").ok_or("KeyError: 'CHR'")?, x.pos("BP").ok_or("KeyError: 'BP'")?);
    let mut order: Vec<usize> = (0..x.nrow()).collect();
    let cmp = |c: &Col, a: usize, b: usize| -> std::cmp::Ordering { match c { Col::Int(v) => v[a].cmp(&v[b]), Col::Float(v) => v[a].partial_cmp(&v[b]).unwrap_or(std::cmp::Ordering::Equal), Col::Str(v) => v[a].cmp(&v[b]) } };
    order.sort_by(|&a, &b| cmp(&x.cols[chr], a, b).then(cmp(&x.cols[bp], a, b)));
    if order.iter().enumerate().any(|(i, &o)| i != o) { x = x.take(&order); }   // already in order: no copy
    x.drop("CHR"); x.drop("BP");
    Ok(drop_duplicates(x, "SNP"))
}
fn concat_rows(mut a: Table, b: Table) -> PyResult<Table> {
    if a.names != b.names { return Err("ValueError: the LD Score files of the chromosomes do not have the same columns".into()); }
    for (ca, cb) in a.cols.iter_mut().zip(b.cols) {
        *ca = match (std::mem::replace(ca, Col::Int(Vec::new())), cb) {
            (Col::Int(mut x), Col::Int(y)) => { x.extend(y); Col::Int(x) }
            (Col::Str(mut x), Col::Str(y)) => { x.extend(y); Col::Str(x) }
            (x, y) if x.is_numeric() && y.is_numeric() => { let mut v = x.f64s(); v.extend(y.f64s()); Col::Float(v) }
            (x, y) => { let mut v: Vec<Option<String>> = (0..x.len()).map(|i| if x.is_na(i) { None } else { Some(x.text(i)) }).collect(); v.extend((0..y.len()).map(|i| if y.is_na(i) { None } else { Some(y.text(i)) })); Col::Str(v) }
        };
    }
    Ok(a)
}

/// `parse.ldscore_fromlist(flist, num)`.
fn ldscore_fromlist(flist: &[String], num: Option<usize>) -> PyResult<Table> {
    let mut out = Table::default();
    for (i, fh) in flist.iter().enumerate() {
        let mut y = ps_ldscore(fh, num)?;
        if i > 0 {
            let (a, b) = (out.col("SNP"), y.col("SNP"));
            if a.len() != b.len() || (0..a.len()).any(|r| crate::l2::key_ref(a, r) != crate::l2::key_ref(b, r)) { return Err("ValueError: LD Scores for concatenation must have identical SNP columns.".into()); }
            y.drop("SNP");
        }
        for (name, col) in y.names.iter().zip(y.cols) { out.push(&if name == "SNP" { name.clone() } else { format!("{name}_{i}") }, col); }
    }
    Ok(out)
}

/// `parse.M_fromlist(flist, num, common)`: the numbers of SNPs behind the LD scores.
fn m_fromlist(flist: &[String], num: Option<usize>, common: bool) -> PyResult<Vec<f64>> {
    let suffix = if common { ".l2.M_5_50" } else { ".l2.M" };
    let parse = |path: &str| -> PyResult<Vec<f64>> {
        let t = std::fs::read_to_string(path).map_err(|e| crate::tbl::no_file(path, &e))?;
        t.lines().next().unwrap_or("").split_whitespace().map(|z| z.parse::<f64>().map_err(|_| format!("ValueError: could not convert string to float: '{z}'"))).collect()
    };
    let mut out = Vec::new();
    for fh in flist {
        match num {
            Some(num) => {
                let rows: Vec<Vec<f64>> = get_present_chrs(fh, num + 1).iter().map(|c| parse(&format!("{}{suffix}", sub_chr(fh, &c.to_string())))).collect::<PyResult<_>>()?;
                if rows.is_empty() { return Err("ValueError: cannot reshape array of size 1 into shape (1,0)".into()); }
                let p = rows[0].len();
                let flat: Vec<f64> = rows.iter().flatten().copied().collect();
                out.extend(sum_rows(&flat, rows.len(), p));
            }
            None => out.extend(parse(&format!("{fh}{suffix}"))?),
        }
    }
    Ok(out)
}

/// The variance pandas gives a column (`DataFrame.var()`): the mean, the squared differences
/// from it, their sum over n - 1.
fn pandas_var(v: &[f64]) -> f64 {
    let n = v.len();
    let avg = pairwise_sum(v) / n as f64;
    pairwise_by(n, &|i| { let d = avg - v[i]; d * d }) / (n as f64 - 1.0)
}

/// `smart_merge(x, y)` on the column SNP: the rows of `x` that have a partner in `y`, in the
/// order of `x`, with the columns of both.
fn merge_on_snp(x: &Table, y: &Table) -> Table {
    use crate::l2::{key_ref, FxMap, KeyRef};
    let ys = y.col("SNP");
    // the first row of every name, and the rows that repeat a name (rare: both sides are without duplicates here)
    let mut pos: FxMap<KeyRef, usize> = Default::default();
    pos.reserve(y.nrow());
    let mut more: FxMap<KeyRef, Vec<usize>> = Default::default();
    for i in 0..y.nrow() { let k = key_ref(ys, i); if k != KeyRef::Na { if pos.contains_key(&k) { more.entry(k).or_default().push(i); } else { pos.insert(k, i); } } }
    let xs = x.col("SNP");
    let (mut ix, mut iy) = (Vec::new(), Vec::new());
    for i in 0..x.nrow() {
        let k = key_ref(xs, i);
        if let Some(&j) = pos.get(&k) { ix.push(i); iy.push(j); if let Some(js) = more.get(&k) { for &j in js { ix.push(i); iy.push(j); } } }
    }
    let mut out = x.take(&ix);
    let ysub = y.take(&iy);
    for (name, col) in ysub.names.iter().zip(ysub.cols) { if name != "SNP" { out.push(name, col); } }
    out
}
fn merge_and_log(log: &mut Logger, ld: &Table, sumstats: &Table, noun: &str) -> PyResult<Table> {
    let s = merge_on_snp(ld, sumstats);
    let msg = format!("After merging with {noun}, {} SNPs remain.", s.nrow());
    if s.nrow() == 0 { return Err(format!("ValueError: {msg}")); }
    log.log(&msg);
    Ok(s)
}

/// `_read_chr_split_files` for LD scores: a ValueError is logged and then met again as the
/// thing the caller tries to use, as in the original.
fn read_ld(a: &Args, log: &mut Logger, chr_flag: &str, flag: &str, noun: &str) -> PyResult<Result<Table, String>> {
    let r = if a.truthy(flag) {
        let f = a.str(flag).unwrap();
        log.log(&format!("Reading {noun} from {f} ... (ldscore_fromlist)"));
        ldscore_fromlist(&splitp(f), None)
    } else if a.truthy(chr_flag) {
        let f = a.str(chr_flag).unwrap();
        log.log(&format!("Reading {noun} from {} ... (ldscore_fromlist)", sub_chr(f, "[1-22]")));
        ldscore_fromlist(&splitp(f), Some(N_CHR))
    } else { return Err("UnboundLocalError: cannot access local variable 'out' where it is not associated with a value".into()); };
    match r {
        Err(e) if e.starts_with("ValueError: ") => { log.log(&format!("Error parsing {noun}.")); Ok(Err(e)) }
        Err(e) => Err(e),
        Ok(t) => Ok(Ok(t)),
    }
}

pub struct LdSumstats { pub m_annot: Vec<f64>, pub w_ld_cname: String, pub ref_ld_cnames: Vec<String>, pub sumstats: Table }

/// `_read_ld_sumstats(args, log, fh, alleles, dropna)`.
fn read_ld_sumstats(a: &Args, log: &mut Logger, fh: &str, alleles: bool) -> PyResult<LdSumstats> {
    let prof = std::env::var("LDSC_FAST_PROFILE").is_ok();
    let t0 = std::time::Instant::now();
    let mut lap = |what: &str| { if prof { eprintln!("profile: {what} at {:.2} s", t0.elapsed().as_secs_f64()); } };
    let sumstats = read_sumstats(log, fh, alleles, true)?;
    lap("summary statistics read");
    let ref_ld = match read_ld(a, log, "--ref-ld-chr", "--ref-ld", "reference panel LD Score")? { Ok(t) => t, Err(_) => return Err("TypeError: object of type 'ValueError' has no len()".into()) };
    log.log(&format!("Read reference panel LD Scores for {} SNPs.", ref_ld.nrow()));
    lap("reference LD scores read");
    let n_annot = ref_ld.names.len() - 1;
    // _read_M
    let m_list: Vec<f64> = if a.truthy("--M") {
        let mut v = Vec::new();
        for x in splitp(a.str("--M").unwrap()) { v.push(x.trim().parse::<f64>().map_err(|_| chain(&format!("ValueError: could not convert string to float: '{x}'"), &format!("ValueError: Could not cast --M to float: (\"could not convert string to float: '{x}'\",)")))?); }
        v
    } else if a.truthy("--ref-ld") { m_fromlist(&splitp(a.str("--ref-ld").unwrap()), None, !a.flag("--not-M-5-50"))? }
    else { m_fromlist(&splitp(a.str("--ref-ld-chr").unwrap()), Some(N_CHR), !a.flag("--not-M-5-50"))? };
    if m_list.len() != n_annot {
        let inner = format!("cannot reshape array of size {} into shape (1,{n_annot})", m_list.len());
        return Err(chain(&format!("ValueError: {inner}"), &format!("ValueError: # terms in --M must match # of LD Scores in --ref-ld.\n('{inner}',)")));
    }
    // _check_variance
    let novar: Vec<bool> = ref_ld.cols[1..].iter().map(|c| pandas_var(&c.f64s()) == 0.0).collect();
    if novar.iter().all(|&b| b) { return Err("ValueError: All LD Scores have zero variance.".into()); }
    log.log("Removing partitioned LD Scores with zero variance.");
    let mut ref_kept = Table::default();
    ref_kept.push("SNP", ref_ld.cols[0].clone());
    let mut m_annot = Vec::new();
    for j in 0..n_annot { if !novar[j] { ref_kept.push(&ref_ld.names[j + 1], ref_ld.cols[j + 1].clone()); m_annot.push(m_list[j]); } }
    // _read_w_ld
    if a.str("--w-ld").map(|s| s.contains(',')).unwrap_or(false) || a.str("--w-ld-chr").map(|s| s.contains(',')).unwrap_or(false) { return Err("ValueError: --w-ld must point to a single fileset (no commas allowed).".into()); }
    let mut w_ld = match read_ld(a, log, "--w-ld-chr", "--w-ld", "regression weight LD Score")? { Ok(t) => t, Err(_) => return Err("AttributeError: 'ValueError' object has no attribute 'columns'".into()) };
    if w_ld.names.len() != 2 { return Err("ValueError: --w-ld may only have one LD Score column.".into()); }
    w_ld.names = vec!["SNP".into(), "LD_weights".into()];
    log.log(&format!("Read regression weight LD Scores for {} SNPs.", w_ld.nrow()));
    lap("weight LD scores read");
    let s1 = merge_and_log(log, &ref_kept, &sumstats, "reference panel LD")?;
    let ref_ld_cnames = ref_kept.names[1..].to_vec();
    drop(sumstats); drop(ref_kept); drop(ref_ld);
    let s = merge_and_log(log, &s1, &w_ld, "regression SNP LD")?;
    drop(s1); drop(w_ld);
    lap("merged");
    let w_ld_cname = s.names.last().unwrap().clone();
    Ok(LdSumstats { m_annot, w_ld_cname, ref_ld_cnames, sumstats: s })
}

fn warn_length(log: &mut Logger, n: usize) { if n < 200000 { log.log("WARNING: number of SNPs less than 200k; this is almost always bad."); } }
fn ref_matrix(s: &Table, names: &[String]) -> Mat {
    let cols: Vec<Vec<f64>> = names.iter().map(|n| s.col(n).f64s()).collect();
    let n = s.nrow();
    let mut d = Vec::with_capacity(n * names.len());
    for i in 0..n { for c in &cols { d.push(c[i]); } }
    Mat::new(n, names.len(), d)
}
fn savetxt(path: &str, rows: &Mat) -> PyResult<()> {
    let mut t = String::new();
    for i in 0..rows.r { t.push_str(&(0..rows.c).map(|j| exponential(rows.at(i, j), 18)).collect::<Vec<_>>().join(" ")); t.push('\n'); }
    write_text(path, &t)
}
fn print_cov(reg: &LdReg, ofh: &str, log: &mut Logger) -> PyResult<()> { log.log(&format!("Printing covariance matrix of the estimates to {ofh}.")); savetxt(ofh, &reg.coef_cov) }
fn print_delete_values(reg: &LdReg, ofh: &str, log: &mut Logger) -> PyResult<()> { log.log(&format!("Printing block jackknife delete values to {ofh}.")); savetxt(ofh, &Mat::new(reg.tot_delete_values.len(), 1, reg.tot_delete_values.clone())) }
fn print_part_delete_values(reg: &LdReg, ofh: &str, log: &mut Logger) -> PyResult<()> { log.log(&format!("Printing partitioned block jackknife delete values to {ofh}.")); savetxt(ofh, &reg.part_delete_values) }

fn py_float_arg(a: &Args, flag: &str) -> PyResult<Option<f64>> {
    match a.str(flag) { None => Ok(None), Some(s) => s.trim().parse::<f64>().map(Some).map_err(|_| format!("ValueError: could not convert string to float: '{s}'")) }
}
/// How a number that may be an integer in Python is printed in a message.
fn num_text(v: f64, int: bool) -> String { if int { (v as i64).to_string() } else { repr_float(v) } }

/// `estimate_h2(args, log)`.
pub fn estimate_h2(a: &Args, log: &mut Logger) -> PyResult<()> {
    let (samp_prev, pop_prev) = (py_float_arg(a, "--samp-prev")?, py_float_arg(a, "--pop-prev")?);
    let mut intercept_h2 = py_float_arg(a, "--intercept-h2")?;
    if a.flag("--no-intercept") { intercept_h2 = Some(1.0); }
    let ls = read_ld_sumstats(a, log, a.str("--h2").unwrap(), false)?;
    let mut sumstats = ls.sumstats;
    warn_length(log, sumstats.nrow());
    let mut n_snp = sumstats.nrow();
    let n_blocks = n_snp.min(a.int("--n-blocks").unwrap() as usize);
    let n_annot = ls.ref_ld_cnames.len();
    let mut chisq_max: Option<(f64, bool)> = a.float("--chisq-max").map(|v| (v, false));
    let mut old_weights = false;
    let mut two_step: Option<(f64, bool)> = a.float("--two-step").map(|v| (v, false));
    if n_annot == 1 {
        if two_step.is_none() && intercept_h2.is_none() { two_step = Some((30.0, true)); }
    } else {
        old_weights = true;
        if chisq_max.is_none() {
            let nmax = sumstats.col("N").f64s().iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let v = 0.001 * nmax;
            chisq_max = Some(if 80.0 > v { (80.0, true) } else { (v, false) });
        }
    }
    let mut chisq: Vec<f64> = sumstats.col("Z").f64s().iter().map(|z| z * z).collect();
    if let Some((cm, int)) = chisq_max {
        let keep: Vec<usize> = (0..n_snp).filter(|&i| chisq[i] < cm).collect();
        sumstats = sumstats.take(&keep);
        log.log(&format!("Removed {} SNPs with chi^2 > {} ({} SNPs remain)", n_snp - keep.len(), num_text(cm, int), keep.len()));
        n_snp = keep.len();
        chisq = keep.iter().map(|&i| chisq[i]).collect();
    }
    if let Some((ts, int)) = two_step { log.log(&format!("Using two-step estimator with cutoff at {}.", num_text(ts, int))); }
    let ref_ld = ref_matrix(&sumstats, &ls.ref_ld_cnames);
    let mut hsqhat = regress::hsq(&chisq, &ref_ld, &sumstats.col(&ls.w_ld_cname).f64s(), &sumstats.col("N").f64s(), &ls.m_annot, n_blocks, intercept_h2, two_step.map(|t| t.0), old_weights)?;
    hsqhat.intercept_int = a.flag("--no-intercept");
    let out = a.str("--out").unwrap();
    if a.flag("--print-cov") { print_cov(&hsqhat, &format!("{out}.cov"), log)?; }
    if a.flag("--print-delete-vals") {
        print_delete_values(&hsqhat, &format!("{out}.delete"), log)?;
        print_part_delete_values(&hsqhat, &format!("{out}.part_delete"), log)?;
    }
    let pk = match (samp_prev, pop_prev) { (Some(p), Some(k)) => Some((p, k)), _ => None };
    log.log(&hsqhat.hsq_summary(&ls.ref_ld_cnames, pk, a.flag("--overlap-annot"))?);
    if a.flag("--overlap-annot") {
        let (overlap, m_tot) = read_annot(a, log)?;
        let text = overlap_output(&hsqhat, &ls.ref_ld_cnames, &overlap, &ls.m_annot, m_tot, a.flag("--print-coefficients"))?;
        write_text(&format!("{out}.results"), &text)?;
        log.log(&format!("Results printed to {out}.results"));
    }
    Ok(())
}

/// `_read_annot(args, log)` with `parse.annot`: the matrix of overlaps between the
/// annotations (annot' annot, summed over the chromosomes) and the number of SNPs.
fn read_annot(a: &Args, log: &mut Logger) -> PyResult<(Mat, usize)> {
    let r: PyResult<(Mat, usize)> = (|| {
        let (flist, num, frq): (Vec<String>, Option<usize>, Option<&str>) = if !a.is_none("--ref-ld") {
            let f = a.str("--ref-ld").unwrap();
            log.log(&format!("Reading annot matrix from {f} ... (annot)"));
            (splitp(f), None, a.str("--frqfile"))
        } else if !a.is_none("--ref-ld-chr") {
            let f = a.str("--ref-ld-chr").unwrap();
            log.log(&format!("Reading annot matrix from {} ... (annot)", sub_chr(f, "[1-22]")));
            (splitp(f), Some(N_CHR), a.str("--frqfile-chr"))
        } else { return Err("UnboundLocalError: cannot access local variable 'overlap_matrix' where it is not associated with a value".into()); };
        let o = ReadOpts { header: true, na_values: na(), ..Default::default() };
        let annot_of = |path: &str, comp: bool, frq: Option<(String, bool)>| -> PyResult<(Vec<Vec<f64>>, usize)> {
            let mut t = expect_table(ps_read_csv(path, &o, comp)?, "drop")?;
            for c in ["SNP", "CHR", "BP", "CM"] { t.drop(c); }
            let mut cols: Vec<Vec<f64>> = t.cols.iter().map(|c| c.f64s()).collect();
            let mut n = t.nrow();
            if let Some((fpath, fcomp)) = frq {
                let mut f = expect_table(ps_read_csv(&fpath, &o, fcomp)?, "columns")?;
                if let Some(k) = f.pos("MAF") { f.names[k] = "FRQ".into(); }
                let fr = f.col("FRQ").f64s();
                let keep: Vec<usize> = (0..n.min(fr.len())).filter(|&i| 0.95 > fr[i] && fr[i] > 0.05).collect();
                cols = cols.iter().map(|c| keep.iter().map(|&i| c[i]).collect()).collect();
                n = keep.len();
            }
            Ok((cols, n))
        };
        let chroms: Vec<Option<usize>> = match num { Some(n) => get_present_chrs(&flist[0], n + 1).into_iter().map(Some).collect(), None => vec![None] };
        if chroms.is_empty() { return Err("IndexError: list index out of range".into()); }
        let name = |fh: &str, c: Option<usize>, suffix: &str| match c { Some(c) => format!("{}{suffix}", sub_chr(fh, &c.to_string())), None => format!("{fh}{suffix}") };
        let mut comp = Vec::new();
        for fh in &flist { comp.push(which_compression(&name(fh, chroms[0], ".annot"))?); }
        let frq_comp = match frq { Some(f) => Some(which_compression(&match num { Some(_) => format!("{}.frq", sub_chr(f, "1")), None => format!("{f}.frq") })?), None => None };
        let mut total: Option<Mat> = None;
        let mut m_tot = 0usize;
        for &c in &chroms {
            let mut cols: Vec<Vec<f64>> = Vec::new();
            let mut n = 0;
            for (i, fh) in flist.iter().enumerate() {
                let fr = frq.map(|f| (format!("{}{}", name(f, c, ".frq"), frq_comp.unwrap().0), frq_comp.unwrap().1));
                let (cs, k) = annot_of(&format!("{}{}", name(fh, c, ".annot"), comp[i].0), comp[i].1, fr)?;
                if i == 0 { n = k; }
                cols.extend(cs);
            }
            let p = cols.len();
            let mut y = Mat::zeros(p, p);
            for i in 0..p { for j in i..p { let mut t = 0.0f64; for l in 0..n { t += cols[i][l] * cols[j][l]; } y.d[i * p + j] = t; y.d[j * p + i] = t; } }
            total = Some(match total { None => y.map(|v| 0.0 + v), Some(t) => Mat::new(p, p, t.d.iter().zip(&y.d).map(|(a, b)| a + b).collect()) });
            m_tot += n;
        }
        Ok((total.unwrap(), m_tot))
    })();
    if r.is_err() { log.log("Error parsing .annot file."); }
    r
}

/// `Hsq._overlap_output(...)` written as `to_csv(sep='\t', index=False)` writes it.
fn overlap_output(h: &LdReg, names: &[String], overlap: &Mat, m_annot: &[f64], m_tot: usize, print_coefficients: bool) -> PyResult<String> {
    let p = h.n_annot;
    let m_tot = m_tot as f64;
    let prop = Mat::new(p, p, (0..p * p).map(|k| overlap.d[k] / m_annot[k % p]).collect());
    let prop_hsq: Vec<f64> = (0..p).map(|i| { let mut t = 0.0f64; for j in 0..p { t += prop.at(i, j) * h.prop[j]; } t }).collect();
    let var: Vec<f64> = (0..p).map(|i| {
        let row: Vec<f64> = (0..p).map(|k| { let mut t = 0.0f64; for j in 0..p { t += prop.at(i, j) * h.prop_cov.at(j, k); } t }).collect();
        let mut t = 0.0f64; for k in 0..p { t += row[k] * prop.at(i, k); } t
    }).collect();
    let se: Vec<f64> = var.iter().map(|&v| (if 0.0 > v || v.is_nan() { if v.is_nan() { v } else { 0.0 } } else { v }).sqrt()).collect();
    let prop_m: Vec<f64> = m_annot.iter().map(|m| m / m_tot).collect();
    let enrichment: Vec<f64> = (0..p).map(|i| prop_hsq[i] / prop_m[i]).collect();
    let enrichment_se: Vec<f64> = (0..p).map(|i| se[i] / prop_m[i]).collect();
    let mut diff = Mat::zeros(p, p);
    for i in 0..p { if m_tot != m_annot[i] { for j in 0..p { diff.d[i * p + j] = overlap.at(i, j) / m_annot[i] - (m_annot[j] - overlap.at(i, j)) / (m_tot - m_annot[i]); } } }
    let diff_est: Vec<f64> = (0..p).map(|i| { let mut t = 0.0f64; for j in 0..p { t += diff.at(i, j) * h.coef[j]; } t }).collect();
    let diff_se: Vec<f64> = (0..p).map(|i| {
        let row: Vec<f64> = (0..p).map(|k| { let mut t = 0.0f64; for j in 0..p { t += diff.at(i, j) * h.coef_cov.at(j, k); } t }).collect();
        let mut t = 0.0f64; for k in 0..p { t += row[k] * diff.at(i, k); } t.sqrt()
    }).collect();
    let diff_p: Vec<String> = (0..p).map(|i| if diff_se[i] == 0.0 { "NA".to_string() } else { let v = 2.0 * fast_scipy::t_sf((diff_est[i] / diff_se[i]).abs(), h.n_blocks as f64); if v.is_nan() { String::new() } else { repr_float(v) } }).collect();
    let mut head = vec!["Category", "Prop._SNPs", "Prop._h2", "Prop._h2_std_error", "Enrichment", "Enrichment_std_error", "Enrichment_p"];
    if print_coefficients { head.extend(["Coefficient", "Coefficient_std_error", "Coefficient_z-score"]); }
    let mut t = format!("{}\n", head.join("\t"));
    // to_csv writes a missing value as an empty field
    let r = |x: f64| if x.is_nan() { String::new() } else { repr_float(x) };
    for i in 0..p {
        let mut f = vec![names[i].clone(), r(prop_m[i]), r(prop_hsq[i]), r(se[i]), r(enrichment[i]), r(enrichment_se[i]), diff_p[i].clone()];
        if print_coefficients { f.extend([r(h.coef[i]), r(h.coef_se[i]), r(h.coef[i] / h.coef_se[i])]); }
        t.push_str(&f.join("\t")); t.push('\n');
    }
    Ok(t)
}

// ---------------------------------------------------------------- genetic correlation
fn complement(c: u8) -> u8 { match c { b'A' => b'T', b'T' => b'A', b'C' => b'G', b'G' => b'C', x => x } }
fn valid_snp(a: &[u8]) -> bool { a.len() == 2 && a.iter().all(|c| b"ACGT".contains(c)) && a[0] != a[1] && a[0] != complement(a[1]) }
/// Membership in MATCH_ALLELES, and FLIP_ALLELES for those: None if the four alleles do not match.
fn flip_alleles(x: &str) -> Option<bool> {
    let b = x.as_bytes();
    if b.len() != 4 || !valid_snp(&b[0..2]) || !valid_snp(&b[2..4]) { return None; }
    let same = b[0] == b[2] && b[1] == b[3];
    let strand = b[0] == complement(b[2]) && b[1] == complement(b[3]);
    let reference = b[0] == b[3] && b[1] == b[2];
    let both = b[0] == complement(b[3]) && b[1] == complement(b[2]);
    if same || strand || reference || both { Some(reference || both) } else { None }
}

fn split_or_none(a: &Args, flag: &str, n: usize) -> PyResult<Vec<Option<f64>>> {
    match a.str(flag) {
        None => Ok(vec![None; n]),
        Some(x) => x.replace('N', "-").split(',').map(|t| { let u = t.trim().to_ascii_lowercase(); match u.as_str() { "nan" | "+nan" | "-nan" => Ok(Some(f64::NAN)), "inf" | "+inf" | "infinity" => Ok(Some(f64::INFINITY)), "-inf" | "-infinity" => Ok(Some(f64::NEG_INFINITY)), _ => t.trim().parse::<f64>().map(Some).map_err(|_| format!("ValueError: could not convert string to float: '{t}'")) } }).collect(),
    }
}

/// `estimate_rg(args, log)`.
pub fn estimate_rg(a: &Args, log: &mut Logger) -> PyResult<()> {
    let rg_paths = splitp(a.str("--rg").unwrap());
    let rg_files: Vec<String> = rg_paths.iter().map(|x| x.rsplit('/').next().unwrap().to_string()).collect();
    if rg_paths.len() < 2 { return Err("ValueError: Must specify at least two phenotypes for rg estimation.".into()); }
    let n_pheno = rg_paths.len();
    let mut intercept_h2 = split_or_none(a, "--intercept-h2", n_pheno)?;
    let mut intercept_gencov = split_or_none(a, "--intercept-gencov", n_pheno)?;
    let samp_prev = split_or_none(a, "--samp-prev", n_pheno)?;
    let pop_prev = split_or_none(a, "--pop-prev", n_pheno)?;
    for (x, name) in [(&intercept_h2, "--intercept-h2"), (&intercept_gencov, "--intercept-gencov"), (&samp_prev, "--samp-prev"), (&pop_prev, "--pop-prev")] {
        if x.len() != n_pheno { return Err(format!("ValueError: {name} must have the same number of arguments as --rg/--h2.")); }
    }
    if a.flag("--no-intercept") { intercept_h2 = vec![Some(1.0); n_pheno]; intercept_gencov = vec![Some(0.0); n_pheno]; }
    let out = a.str("--out").unwrap();
    let out_prefix = format!("{out}{}", rg_files[0]);
    let ls = read_ld_sumstats(a, log, &rg_paths[0], true)?;
    let mut sumstats = ls.sumstats;
    let n_annot = ls.m_annot.len();
    let two_step: Option<(f64, bool)> = a.float("--two-step").map(|v| (v, false));
    // `if n_annot == 1 and args.two_step is None and args.intercept_h2 is None` of the original never
    // holds here (intercept_h2 has just been made a list), so the two-step estimator is used only when asked for
    let _ = n_annot;
    if let Some((ts, int)) = two_step { log.log(&format!("Using two-step estimator with cutoff at {}.", num_text(ts, int))); }
    // rename of the first trait's columns, once
    for (from, to) in [("N", "N1"), ("Z", "Z1")] { if let Some(k) = sumstats.pos(from) { sumstats.names[k] = to.into(); } }
    let mut results: Vec<Option<Rg>> = Vec::new();
    for (i, p2) in rg_paths[1..].iter().enumerate() {
        log.log(&format!("Computing rg for phenotype {}/{}", i + 2, n_pheno));
        let r: PyResult<Rg> = (|| {
            // _read_other_sumstats
            log.log(&format!("Reading summary statistics from {p2} ..."));
            let other = match ps_sumstats(p2, true, false) { Ok(t) => t, Err(e) if e.contains("'NoneType' object has no attribute 'dropna'") => return Err("TypeError: object of type 'NoneType' has no len()".into()), Err(e) if e.contains("'str' object has no attribute 'dropna'") => { log.log(&format!("Read summary statistics for {} SNPs.", 0)); return Err(e); } Err(e) => return Err(e) };
            log.log(&format!("Read summary statistics for {} SNPs.", other.nrow()));
            let m = other.nrow();
            let n_before = other.nrow();
            let mut other = drop_duplicates(other, "SNP");
            let _ = n_before;
            if m > other.nrow() { log.log(&format!("Dropped {} SNPs with duplicated rs numbers.", m - other.nrow())); }
            for (from, to) in [("A1", "A1x"), ("A2", "A2x"), ("N", "N2"), ("Z", "Z2")] { if let Some(k) = other.pos(from) { other.names[k] = to.into(); } }
            let lp = merge_and_log(log, &sumstats, &other, "summary statistics")?;
            drop(other);
            let keep: Vec<usize> = (0..lp.nrow()).filter(|&r| lp.cols.iter().all(|c| !c.is_na(r))).collect();
            let mut lp = lp.into_rows(&keep);
            let alleles: Vec<String> = (0..lp.nrow()).map(|r| format!("{}{}{}{}", lp.col("A1").text(r), lp.col("A2").text(r), lp.col("A1x").text(r), lp.col("A2x").text(r))).collect();
            if !a.flag("--no-check-alleles") {
                let ok: Vec<usize> = (0..lp.nrow()).filter(|&r| flip_alleles(&alleles[r]).is_some()).collect();
                if ok.is_empty() { return Err("ValueError: 0 SNPs with valid alleles.".into()); }
                log.log(&format!("{} SNPs with valid alleles.", ok.len()));
                // _align_alleles goes over every row of before the selection: the first that does not match stops it
                // correction: the rows that were just removed are not looked at again
                if let Some(bad) = alleles.iter().find(|x| flip_alleles(x).is_none()).filter(|_| crate::exact()) {
                    return Err(chain(&format!("KeyError: '{bad}'"), &format!("KeyError: 'Incompatible alleles in .sumstats files: {bad}. Did you forget to use --merge-alleles with munge_sumstats.py?'")));
                }
                let z2: Vec<f64> = lp.col("Z2").f64s().iter().zip(&alleles).map(|(z, x)| match flip_alleles(x) { Some(true) => z * -1.0, _ => z * 1.0 }).collect();
                let k = lp.pos("Z2").unwrap();
                lp.cols[k] = Col::Float(z2);
                lp = lp.into_rows(&ok);
            }
            for c in ["A1", "A1x", "A2", "A2x"] { lp.drop(c); }
            // _check_ld_condnum
            let ref_ld = ref_matrix(&lp, &ls.ref_ld_cnames);
            let cond = fast_numpy::linalg::cond(&ref_ld.d, ref_ld.r, ref_ld.c).map_err(crate::jackknife::linalg_err)?;
            if cond.is_infinite() { return Err("OverflowError: cannot convert float infinity to integer".into()); }
            if cond.is_nan() { return Err("ValueError: cannot convert float NaN to integer".into()); }
            let cond_num = cond.trunc();
            if cond_num > 100000.0 {
                let warn = format!("WARNING: LD Score matrix condition number is {}. ", cond_num as i64);
                if a.flag("--invert-anyway") { log.log(&format!("{warn}Inverting anyway because the --invert-anyway flag is set.")); } else { return Err(format!("ValueError: {warn}Remove collinear LD Scores. ")); }
            }
            warn_length(log, lp.nrow());
            // _rg
            let mut n_snp = lp.nrow();
            if let Some(cm) = a.float("--chisq-max") {
                let (z1, z2) = (lp.col("Z1").f64s(), lp.col("Z2").f64s());
                let keep: Vec<usize> = (0..n_snp).filter(|&r| z1[r] * z1[r] * (z2[r] * z2[r]) < cm * cm).collect();
                n_snp = keep.len();
                lp = lp.take(&keep);
            }
            let n_blocks = (a.int("--n-blocks").unwrap() as usize).min(n_snp);
            let ref_ld = ref_matrix(&lp, &ls.ref_ld_cnames);
            regress::rg(&lp.col("Z1").f64s(), &lp.col("Z2").f64s(), &ref_ld, &lp.col(&ls.w_ld_cname).f64s(), &lp.col("N1").f64s(), &lp.col("N2").f64s(), &ls.m_annot,
                intercept_h2[0], intercept_h2[i + 1], intercept_gencov[i + 1], n_blocks, two_step.map(|t| t.0))
        })();
        let r = r.and_then(|mut rghat| {
            if a.flag("--no-intercept") { rghat.hsq1.intercept_int = true; rghat.hsq2.intercept_int = true; rghat.gencov.intercept_int = true; }
            // _print_gencor
            let l = |x: &str| format!("{x}{}", "-".repeat(x.replace('\n', "").chars().count()));
            let pk = |k: usize| match (samp_prev[k], pop_prev[k]) { (Some(p), Some(q)) => Some((p, q)), _ => None };
            if i == 0 { log.log(&l("\nHeritability of phenotype 1\n")); log.log(&rghat.hsq1.hsq_summary(&ls.ref_ld_cnames, pk(0), false)?); }
            log.log(&l(&format!("\nHeritability of phenotype {}/{}\n", i + 2, n_pheno)));
            log.log(&rghat.hsq2.hsq_summary(&ls.ref_ld_cnames, pk(i + 1), false)?);
            log.log(&l("\nGenetic Covariance\n"));
            log.log(&rghat.gencov.gencov_summary(&ls.ref_ld_cnames, [samp_prev[0], samp_prev[i + 1]], [pop_prev[0], pop_prev[i + 1]])?);
            log.log(&l("\nGenetic Correlation\n"));
            log.log(&format!("{}\n", rghat.summary()));
            let pre = format!("{out_prefix}_{}", rg_files[i + 1]);
            if a.flag("--print-cov") { print_cov(&rghat.hsq1, &format!("{pre}.hsq1.cov"), log)?; print_cov(&rghat.hsq2, &format!("{pre}.hsq2.cov"), log)?; print_cov(&rghat.gencov, &format!("{pre}.gencov.cov"), log)?; }
            if a.flag("--print-delete-vals") { print_delete_values(&rghat.hsq1, &format!("{pre}.hsq1.delete"), log)?; print_delete_values(&rghat.hsq2, &format!("{pre}.hsq2.delete"), log)?; print_delete_values(&rghat.gencov, &format!("{pre}.gencov.delete"), log)?; }
            Ok(rghat)
        });
        match r {
            Ok(rghat) => results.push(Some(rghat)),
            Err(e) => {
                log.log(&format!("ERROR computing rg for phenotype {}/{}, from file {}.", i + 2, n_pheno, rg_paths[i + 1]));
                log.log(&format!("{}\n", crate::traceback(&e)));
                if results.len() <= i { results.push(None); }
            }
        }
    }
    let liab = !a.is_none("--samp-prev") && !a.is_none("--pop-prev") && samp_prev.iter().all(|v| v.is_some()) && pop_prev.iter().all(|v| v.is_some());
    log.log(&format!("\nSummary of Genetic Correlation Results\n{}", crate::show::rg_table(&rg_paths, &results, if liab { Some((&samp_prev[..], &pop_prev[..])) } else { None })?));
    let _ = Val::None;
    Ok(())
}

/// `cell_type_specific(args, log)`: for every line of `--ref-ld-chr-cts` a regression of the
/// baseline annotations with the cell-type annotation in front, and the coefficient of the
/// latter. The pinned original stops at its first regression (`.loc[:, 1:]` on a frame whose
/// columns have names); `--exact` stops there too, and without it the selection is by
/// position, as it was meant.
pub fn cell_type_specific(a: &Args, log: &mut Logger) -> PyResult<()> {
    let mut intercept_h2 = py_float_arg(a, "--intercept-h2")?;
    if a.flag("--no-intercept") { intercept_h2 = Some(1.0); }
    let ls = read_ld_sumstats(a, log, a.str("--h2-cts").unwrap(), false)?;
    let mut sumstats = ls.sumstats;
    warn_length(log, sumstats.nrow());
    let n_snp = sumstats.nrow();
    let n_blocks = n_snp.min(a.int("--n-blocks").unwrap() as usize);
    let (chisq_max, int) = match a.float("--chisq-max") {
        Some(v) => (v, false),
        None => { let v = 0.001 * sumstats.col("N").f64s().iter().copied().fold(f64::NEG_INFINITY, f64::max); if 80.0 > v { (80.0, true) } else { (v, false) } }
    };
    let chisq: Vec<f64> = sumstats.col("Z").f64s().iter().map(|z| z * z).collect();
    let keep: Vec<usize> = (0..n_snp).filter(|&i| chisq[i] < chisq_max).collect();
    sumstats = sumstats.take(&keep);
    log.log(&format!("Removed {} SNPs with chi^2 > {} ({} SNPs remain)", n_snp - keep.len(), num_text(chisq_max, int), keep.len()));
    let chisq: Vec<f64> = keep.iter().map(|&i| chisq[i]).collect();
    let all_regr = ref_matrix(&sumstats, &ls.ref_ld_cnames);
    let cts_file = a.str("--ref-ld-chr-cts").ok_or("TypeError: expected str, bytes or os.PathLike object, not NoneType")?;
    let lines = std::fs::read_to_string(cts_file).map_err(|e| crate::tbl::no_file(cts_file, &e))?;
    let mut results: Vec<(String, f64, f64, f64)> = Vec::new();
    for line in lines.lines() {
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.len() != 2 { return Err(if f.len() < 2 { format!("ValueError: not enough values to unpack (expected 2, got {})", f.len()) } else { "ValueError: too many values to unpack (expected 2)".to_string() }); }
        let (name, ct_ld_chr) = (f[0], f[1]);
        log.log(&format!("Reading cts reference panel LD Score from {} ... (ldscore_fromlist)", sub_chr(ct_ld_chr, "[1-22]")));
        let cts_all = match ldscore_fromlist(&splitp(ct_ld_chr), Some(N_CHR)) { Ok(t) => t, Err(e) if e.starts_with("ValueError: ") => { log.log("Error parsing cts reference panel LD Score."); return Err("TypeError: Can only merge Series or DataFrame objects, a <class 'ValueError'> was passed".into()); } Err(e) => return Err(e) };
        log.log("Performing regression.");
        if crate::exact() { return Err("TypeError: cannot do slice indexing on Index with these indexers [1] of type int".into()); }
        // a left join on the SNPs of the regression
        let mut pos: HashMap<Key, usize> = HashMap::new();
        for i in 0..cts_all.nrow() { pos.entry(key(cts_all.col("SNP"), i)).or_insert(i); }
        let k = cts_all.names.len() - 1;
        let cts_cols: Vec<Vec<f64>> = cts_all.cols[1..].iter().map(|c| c.f64s()).collect();
        let n = sumstats.nrow();
        let p = k + all_regr.c;
        let mut d = Vec::with_capacity(n * p);
        for i in 0..n {
            match pos.get(&key(sumstats.col("SNP"), i)) { Some(&j) => { for c in &cts_cols { d.push(c[j]); } } None => return Err("ValueError: Missing some LD scores from cts files. Are you sure all SNPs in ref-ld-chr are also in ref-ld-chr-cts".into()) }
            d.extend_from_slice(&all_regr.d[i * all_regr.c..(i + 1) * all_regr.c]);
        }
        if d.iter().any(|v| v.is_nan()) { return Err("ValueError: Missing some LD scores from cts files. Are you sure all SNPs in ref-ld-chr are also in ref-ld-chr-cts".into()); }
        let ref_ld = Mat::new(n, p, d);
        let mut m_annot = m_fromlist(&splitp(ct_ld_chr), Some(N_CHR), !a.flag("--not-M-5-50"))?;
        m_annot.extend_from_slice(&ls.m_annot);
        let hsqhat = regress::hsq(&chisq, &ref_ld, &sumstats.col(&ls.w_ld_cname).f64s(), &sumstats.col("N").f64s(), &m_annot, n_blocks, intercept_h2, None, true)?;
        let ratio = |c: f64, se: f64| -> PyResult<f64> { if se == 0.0 { Err(format!("FloatingPointError: {} encountered in scalar divide", if c == 0.0 || c.is_nan() { "invalid value" } else { "divide by zero" })) } else { Ok(c / se) } };
        results.push((name.to_string(), hsqhat.coef[0], hsqhat.coef_se[0], fast_scipy::norm_sf(ratio(hsqhat.coef[0], hsqhat.coef_se[0])?)));
        if a.flag("--print-all-cts") {
            for i in 1..ct_ld_chr.split(',').count() { results.push((format!("{name}_{i}"), hsqhat.coef[i], hsqhat.coef_se[i], fast_scipy::norm_sf(ratio(hsqhat.coef[i], hsqhat.coef_se[i])?))); }
        }
    }
    let order = fast_pandas::stats::sort_order(&results.iter().map(|r| r.3).collect::<Vec<_>>());
    let mut text = String::from("Name\tCoefficient\tCoefficient_std_error\tCoefficient_P_value\n");
    let cell = |x: f64| if x.is_nan() { String::new() } else { repr_float(x) };
    for &i in &order { let r = &results[i]; text.push_str(&format!("{}\t{}\t{}\t{}\n", r.0, cell(r.1), cell(r.2), cell(r.3))); }
    let out = a.str("--out").unwrap();
    write_text(&format!("{out}.cell_type_results.txt"), &text)?;
    log.log(&format!("Results printed to {out}.cell_type_results.txt"));
    Ok(())
}
