// SPDX-License-Identifier: GPL-3.0-or-later
// Part of ldsc_fast (https://github.com/fast-genetics/ldsc_fast). See LICENSE and THIRD_PARTY.md.
//! `ldsc.py --l2`: the function `ldscore(args, log)` of the original.
use crate::args::Args;
use crate::ldscore::{get_block_lefts, Bed};
use crate::log::Logger;
use crate::show;
use crate::tbl::{read_table, Col, ReadOpts, Table};
use crate::PyResult;
use fast_numpy::reduce::{pairwise_sum, sum_rows};
use fast_numpy::text::{fixed, repr_float};
use std::collections::HashMap;
use std::io::Write;

pub fn write_gz(path: &str, text: &str) -> PyResult<()> {
    let f = std::fs::File::create(path).map_err(|e| crate::tbl::no_file(path, &e))?;
    let mut g = flate2::write::GzEncoder::new(f, flate2::Compression::default());
    g.write_all(text.as_bytes()).and_then(|_| g.finish().map(|_| ())).map_err(|e| format!("OSError: {e}"))
}
pub fn write_text(path: &str, text: &str) -> PyResult<()> { std::fs::write(path, text).map_err(|e| crate::tbl::no_file(path, &e)) }

/// A value of an identifier column with its type, as pandas compares them: the integer 7
/// and the text "7" are different.
#[derive(Clone, PartialEq, Eq, Hash, Debug)]
pub enum Key { I(i64), F(u64), S(String), Na }
pub fn key(c: &Col, i: usize) -> Key {
    match c { Col::Int(v) => Key::I(v[i]), Col::Float(v) => if v[i].is_nan() { Key::Na } else if v[i] == v[i].trunc() && v[i].abs() < 9e15 { Key::I(v[i] as i64) } else { Key::F(v[i].to_bits()) }, Col::Str(v) => match &v[i] { Some(s) => Key::S(s.clone()), None => Key::Na } }
}

/// The same without copying the text, for the joins over millions of names.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum KeyRef<'a> { I(i64), F(u64), S(&'a str), Na }
pub fn key_ref(c: &Col, i: usize) -> KeyRef<'_> {
    match c { Col::Int(v) => KeyRef::I(v[i]), Col::Float(v) => if v[i].is_nan() { KeyRef::Na } else if v[i] == v[i].trunc() && v[i].abs() < 9e15 { KeyRef::I(v[i] as i64) } else { KeyRef::F(v[i].to_bits()) }, Col::Str(v) => match &v[i] { Some(s) => KeyRef::S(s.as_str()), None => KeyRef::Na } }
}
/// A fast hash for those joins (the multiply-rotate hash of the Rust compiler).
#[derive(Default, Clone, Copy)]
pub struct Fx(u64);
impl std::hash::Hasher for Fx {
    fn finish(&self) -> u64 { self.0 }
    fn write(&mut self, bytes: &[u8]) {
        let mut h = self.0;
        let mut ch = bytes.chunks_exact(8);
        for c in &mut ch { h = (h.rotate_left(5) ^ u64::from_le_bytes(c.try_into().unwrap())).wrapping_mul(0x517c_c1b7_2722_0a95); }
        for &b in ch.remainder() { h = (h.rotate_left(5) ^ b as u64).wrapping_mul(0x517c_c1b7_2722_0a95); }
        self.0 = h;
    }
    fn write_u64(&mut self, x: u64) { self.0 = (self.0.rotate_left(5) ^ x).wrapping_mul(0x517c_c1b7_2722_0a95); }
    fn write_usize(&mut self, x: usize) { self.write_u64(x as u64); }
    fn write_u8(&mut self, x: u8) { self.write_u64(x as u64); }
}
pub type FxMap<K, V> = HashMap<K, V, std::hash::BuildHasherDefault<Fx>>;
pub type FxSet<K> = std::collections::HashSet<K, std::hash::BuildHasherDefault<Fx>>;

/// `__filter__(fname, noun, verb, merge_obj)`: the positions of a left join of the ids of
/// the panel with the ids of the list. An id that is twice in the list is twice in the
/// join, which shifts the positions after it, as in the original.
fn filter(fname: &str, noun: &str, verb: &str, ids: &Col) -> PyResult<Vec<usize>> {
    let x = read_table(fname, &ReadOpts { usecols_pos: Some(vec![0]), ..Default::default() })?;
    let list = &x.cols[0];
    println!("Read list of {} {noun} to {verb} from {fname}", list.len());
    let mut count: HashMap<Key, usize> = HashMap::new();
    for i in 0..list.len() { let k = key(list, i); if k != Key::Na { *count.entry(k).or_insert(0) += 1; } }
    let (mut merged, mut pos) = (Vec::new(), 0usize);
    for i in 0..ids.len() {
        match count.get(&key(ids, i)) { Some(&k) => { for _ in 0..k { merged.push(pos); pos += 1; } } None => pos += 1 }
    }
    if merged.is_empty() { return Err(format!("ValueError: No {noun} retained for analysis")); }
    println!("After merging, {} {noun} remain", merged.len());
    Ok(merged)
}

/// The annotation matrix: m rows of n_a values, with whether NumPy holds it as integers.
struct Annot { d: Vec<f64>, n_a: usize, int: bool, names: Option<Vec<String>> }
impl Annot {
    fn take(&self, rows: &[usize]) -> Annot { let mut d = Vec::with_capacity(rows.len() * self.n_a); for &i in rows { d.extend_from_slice(&self.d[i * self.n_a..(i + 1) * self.n_a]); } Annot { d, n_a: self.n_a, int: self.int, names: self.names.clone() } }
    fn m(&self) -> usize { if self.n_a == 0 { 0 } else { self.d.len() / self.n_a } }
    /// `numpy.sum(annot, axis=0)` of the selected rows, each as Python prints it
    fn col_sums(&self, rows: Option<&[usize]>) -> Vec<String> {
        let sub; let a = match rows { Some(r) => { sub = self.take(r); &sub } None => self };
        let s = sum_rows(&a.d, a.m(), a.n_a);
        s.iter().map(|&v| if self.int { (v as i64).to_string() } else { repr_float(v) }).collect()
    }
}
fn matrix_of(t: &Table, from: usize) -> PyResult<Annot> {
    let cols = &t.cols[from..];
    if cols.iter().any(|c| !c.is_numeric()) { return Err("TypeError: can't multiply sequence by non-int of type 'float'".into()); }
    let (m, n_a) = (t.nrow(), cols.len());
    let fs: Vec<Vec<f64>> = cols.iter().map(|c| c.f64s()).collect();
    let mut d = Vec::with_capacity(m * n_a);
    for i in 0..m { for c in &fs { d.push(c[i]); } }
    Ok(Annot { d, n_a, int: cols.iter().all(|c| matches!(c, Col::Int(_))), names: Some(t.names[from..].to_vec()) })
}

pub fn ldscore(a: &Args, log: &mut Logger) -> PyResult<()> {
    let bfile = a.str("--bfile").unwrap();
    let (snp_file, ind_file, array_file) = (format!("{bfile}.bim"), format!("{bfile}.fam"), format!("{bfile}.bed"));
    let bim = read_table(&snp_file, &ReadOpts { usecols_pos: Some((0..6).collect()), names: Some(["CHR", "SNP", "CM", "BP", "A1", "A2"].iter().map(|s| s.to_string()).collect()), ..Default::default() })?;
    let m = bim.nrow();
    log.log(&format!("Read list of {m} SNPs from {snp_file}"));
    let mut keep_snps: Option<Vec<usize>> = None;
    let mut annot: Option<Annot> = None;
    let mut n_annot = 1usize;
    let mut cts_annot = false;
    if let Some(f) = a.str("--annot") {
        let r: PyResult<Annot> = (|| {
            let t = read_table(f, &ReadOpts { header: true, ..Default::default() })?;
            if a.flag("--thin-annot") {
                log.log(&format!("Read {} annotations for {} SNPs from {f}", t.names.len(), t.nrow()));
                matrix_of(&t, 0)
            } else {
                log.log(&format!("Read {} annotations for {} SNPs from {f}", t.names.len() as i64 - 4, t.nrow()));
                let am = matrix_of(&t, 4)?;
                let snp = t.pos("SNP").ok_or("AttributeError: 'DataFrame' object has no attribute 'SNP'")?;
                if t.nrow() != m { return Err(format!("ValueError: operands could not be broadcast together with shapes ({},) ({m},) ", t.nrow())); }
                if (0..m).any(|i| key(&t.cols[snp], i) != key(bim.col("SNP"), i)) { return Err("ValueError: The .annot file must contain the same SNPs in the same order as the .bim file.".into()); }
                Ok(am)
            }
        })();
        match r { Ok(am) => { n_annot = am.n_a; annot = Some(am); } Err(e) => { log.log("Error parsing .annot file"); return Err(e); } }
    } else if let Some(f) = a.str("--extract") {
        keep_snps = Some(filter(f, "SNPs", "include", bim.col("SNP"))?);
    } else if let (Some(cts_bin), Some(cts_breaks)) = (a.str("--cts-bin"), a.str("--cts-breaks")) {
        let cts_fnames: Vec<&str> = cts_bin.split(',').collect();
        let cts_breaks = cts_breaks.replace('N', "-");
        let mut breaks: Vec<Vec<f64>> = Vec::new();
        for y in cts_breaks.split('x') {
            let mut b = Vec::new();
            for x in y.split(',') { b.push(x.trim().parse::<f64>().map_err(|_| format!("ValueError: --cts-breaks must be a comma-separated list of numbers: (\"could not convert string to float: '{x}'\",)"))?); }
            breaks.push(b);
        }
        if breaks.len() != cts_fnames.len() { return Err("ValueError: Need to specify one set of breaks for each file in --cts-bin.".into()); }
        let cts_colnames: Vec<String> = match a.str("--cts-names") {
            Some(s) => { let c: Vec<String> = s.split(',').map(|x| x.to_string()).collect(); if c.len() != cts_fnames.len() { return Err("ValueError: Must specify either no --cts-names or one value for each file in --cts-bin.".into()); } c }
            None => (0..cts_fnames.len()).map(|i| format!("ANNOT{i}")).collect(),
        };
        log.log(&format!("Reading numbers with which to bin SNPs from {cts_bin}"));
        let (mut levels, mut full_labs): (Vec<Vec<usize>>, Vec<Vec<String>>) = (Vec::new(), Vec::new());
        for (i, fh) in cts_fnames.iter().enumerate() {
            let t = read_table(fh, &ReadOpts { names: Some(vec!["SNP".into(), "ANNOT".into()]), ..Default::default() })?;
            if t.nrow() != m || (0..m).any(|r| key(t.col("SNP"), r) != key(bim.col("SNP"), r)) { return Err("ValueError: --cts-bin and the .bim file must have identical SNP columns.".into()); }
            let int_vals = matches!(t.col("ANNOT"), Col::Int(_));
            let vec = t.col("ANNOT").f64s();
            let max_cts = vec.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let min_cts = vec.iter().copied().fold(f64::INFINITY, f64::min);
            let mut cut_breaks = breaks[i].clone();
            let num = |v: f64, is_int: bool| if is_int { (v as i64).to_string() } else { repr_float(v) };
            let mut name_breaks: Vec<(f64, String)> = cut_breaks.iter().map(|&b| (b, repr_float(b))).collect();
            if cut_breaks.iter().all(|&b| b >= max_cts) || cut_breaks.iter().all(|&b| b <= min_cts) { return Err("ValueError: All breaks lie outside the range of the cts variable.".into()); }
            if cut_breaks.iter().all(|&b| b <= max_cts) { name_breaks.push((max_cts, num(max_cts, int_vals))); cut_breaks.push(max_cts + 1.0); }
            if cut_breaks.iter().all(|&b| b >= min_cts) { name_breaks.push((min_cts, num(min_cts, int_vals))); cut_breaks.push(min_cts - 1.0); }
            name_breaks.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
            cut_breaks.sort_by(|x, y| x.partial_cmp(y).unwrap());
            let n_breaks = cut_breaks.len();
            let mut nb: Vec<String> = name_breaks.into_iter().map(|x| x.1).collect();
            nb[0] = "min".into();
            let last = nb.len() - 1;
            nb[last] = "max".into();
            let labs: Vec<String> = (0..n_breaks - 1).map(|k| format!("{}_{}", nb[k], nb[k + 1])).collect();
            // pandas.cut: the bin k holds cut_breaks[k] < v <= cut_breaks[k + 1]
            let lev: Vec<usize> = vec.iter().map(|&v| (0..n_breaks - 1).find(|&k| cut_breaks[k] < v && v <= cut_breaks[k + 1]).unwrap_or(usize::MAX)).collect();
            levels.push(lev);
            full_labs.push(labs);
        }
        // one column per combination of bins, the first variable slowest
        let sizes: Vec<usize> = full_labs.iter().map(|l| l.len()).collect();
        let n_a: usize = sizes.iter().product();
        let mut d = vec![0.0f64; m * n_a];
        for r in 0..m {
            let mut idx = 0usize;
            let mut ok = true;
            for (v, lev) in levels.iter().enumerate() { if lev[r] == usize::MAX { ok = false; break; } idx = idx * sizes[v] + lev[r]; }
            if !ok { return Err("ValueError: Some SNPs have no annotation in --cts-bin. This is a bug!".into()); }
            d[r * n_a + idx] = 1.0;
        }
        let mut names = Vec::with_capacity(n_a);
        for k in 0..n_a {
            let (mut rem, mut parts) = (k, vec![String::new(); sizes.len()]);
            for v in (0..sizes.len()).rev() { parts[v] = format!("{}_{}", cts_colnames[v], full_labs[v][rem % sizes[v]]); rem /= sizes[v]; }
            names.push(parts.join("_"));
        }
        n_annot = n_a;
        annot = Some(Annot { d, n_a, int: true, names: Some(names) });
        cts_annot = true;
    }
    let fam = read_table(&ind_file, &ReadOpts { usecols_pos: Some(vec![1]), names: Some(vec!["IID".into()]), ..Default::default() })?;
    let n = fam.nrow();
    log.log(&format!("Read list of {n} individuals from {ind_file}"));
    let keep_indivs = match a.str("--keep") { Some(f) if !f.is_empty() => Some(filter(f, "individuals", "include", fam.col("IID"))?), _ => None };
    log.log(&format!("Reading genotypes from {array_file}"));
    let (geno, filtered) = Bed::read(&array_file, m, n, keep_snps.as_deref(), keep_indivs.as_deref(), a.float("--maf"))?;
    for msg in &filtered.messages { println!("{msg}"); }
    if let Some(am) = annot.as_mut() { *am = am.take(&geno.kept_snps); }
    let winds = [a.truthy("--ld-wind-snps"), a.truthy("--ld-wind-kb"), a.truthy("--ld-wind-cm")];
    if winds.iter().filter(|&&x| x).count() != 1 { return Err("ValueError: Must specify exactly one --ld-wind option".into()); }
    let (max_dist, coords): (f64, Vec<f64>) = if winds[0] {
        (a.int("--ld-wind-snps").unwrap() as f64, (0..geno.m).map(|i| i as f64).collect())
    } else if winds[1] {
        let bp = bim.col("BP").f64s();
        (a.float("--ld-wind-kb").unwrap() * 1000.0, geno.kept_snps.iter().map(|&i| bp[i]).collect())
    } else {
        let cm = bim.col("CM").f64s();
        (a.float("--ld-wind-cm").unwrap(), geno.kept_snps.iter().map(|&i| cm[i]).collect())
    };
    let block_left = get_block_lefts(&coords, max_dist);
    if block_left[block_left.len() - 1] == 0 && !a.flag("--yes-really") {
        return Err("ValueError: Do you really want to compute whole-chomosome LD Score? If so, set the --yes-really flag (warning: it will use a lot of time / memory)".into());
    }
    let mut scale_suffix = String::new();
    if !a.is_none("--pq-exp") {
        let exp_text = match a.int("--pq-exp") { Some(i) => i.to_string(), None => repr_float(a.float("--pq-exp").unwrap()) };
        let e = a.float("--pq-exp").unwrap();
        log.log(&format!("Computing LD with pq ^ {exp_text}."));
        log.log("Note that LD Scores with pq raised to a nonzero power are not directly comparable to normal LD Scores.");
        scale_suffix = format!("_S{exp_text}");
        let pq: Vec<f64> = geno.maf.iter().map(|&f| fast_numpy::umath::power(f * (1.0 - f), e)).collect();
        annot = Some(match annot {
            Some(am) => Annot { d: (0..am.d.len()).map(|k| am.d[k] * pq[k / am.n_a]).collect(), n_a: am.n_a, int: false, names: am.names },
            None => Annot { d: pq, n_a: 1, int: false, names: None },
        });
    }
    log.log("Estimating LD Score.");
    let ln = geno.ld_score_var_blocks(&block_left, a.int("--chunk-size").unwrap() as usize, annot.as_ref().map(|am| (&am.d[..], am.n_a)))?;
    let ld_names: Vec<String> = if n_annot == 1 { vec![format!("L2{scale_suffix}")] } else { annot.as_ref().unwrap().names.as_ref().unwrap().iter().map(|y| format!("{y}L2{scale_suffix}")).collect() };
    let out = a.str("--out").unwrap();
    let out_fname = format!("{out}.l2.ldscore");
    let k = ld_names.len();
    // the rows that are printed
    let mut rows: Vec<usize> = (0..geno.m).collect();
    if let Some(f) = a.str("--print-snps") {
        if !f.is_empty() {
            let t = read_table(f, &ReadOpts { sep: Some(','), ..Default::default() })?;
            if t.names.len() > 1 { return Err("ValueError: --print-snps must refer to a file with a one column of SNP IDs.".into()); }
            log.log(&format!("Reading list of {} SNPs for which to print LD Scores from {f}", t.nrow()));
            let want: std::collections::HashSet<Key> = (0..t.nrow()).map(|i| key(&t.cols[0], i)).collect();
            rows.retain(|&r| want.contains(&key(bim.col("SNP"), geno.kept_snps[r])));
            if rows.is_empty() { return Err("ValueError: After merging with --print-snps, no SNPs remain.".into()); }
            log.log(&format!("After merging with --print-snps, LD Scores for {} SNPs will be printed.", rows.len()));
        }
    }
    log.log(&format!("Writing LD Scores for {} SNPs to {out_fname}.gz", rows.len()));
    let mut text = format!("CHR\tSNP\tBP\t{}\n", ld_names.join("\t"));
    for &r in &rows {
        let i = geno.kept_snps[r];
        text.push_str(&format!("{}\t{}\t{}", bim.col("CHR").text(i), bim.col("SNP").text(i), bim.col("BP").text(i)));
        for c in 0..k { text.push('\t'); text.push_str(&fixed(ln[r * k + c], 3)); }
        text.push('\n');
    }
    write_gz(&format!("{out_fname}.gz"), &text)?;
    let common: Vec<usize> = (0..geno.m).filter(|&r| geno.maf[r] > 0.05).collect();
    let (m_all, m_5_50): (Vec<String>, Vec<String>) = match &annot {
        Some(am) => (am.col_sums(None), am.col_sums(Some(&common))),
        None => (vec![geno.m.to_string()], vec![common.len().to_string()]),
    };
    write_text(&format!("{out}.l2.M"), &format!("{}\n", m_all.join("\t")))?;
    write_text(&format!("{out}.l2.M_5_50"), &format!("{}\n", m_5_50.join("\t")))?;
    if cts_annot && !a.flag("--no-print-annot") {
        let am = annot.as_ref().unwrap();
        let mut text = format!("CHR\tSNP\tBP\tCM\t{}\n", ld_names.join("\t"));
        for r in 0..geno.m {
            let i = geno.kept_snps[r];
            text.push_str(&format!("{}\t{}\t{}\t{}", bim.col("CHR").text(i), bim.col("SNP").text(i), bim.col("BP").text(i), bim.col("CM").text(i)));
            for c in 0..am.n_a { text.push('\t'); text.push_str(&(am.d[r * am.n_a + c] as i64).to_string()); }
            text.push('\n');
        }
        log.log(&format!("Writing annot matrix produced by --cts-bin to {out_fname}.gz"));
        write_gz(&format!("{out}.annot.gz"), &text)?;
    }
    // the summaries of the log
    log.log(&format!("\nSummary of LD Scores in {out_fname}.gz"));
    let mut cols: Vec<(String, Vec<f64>)> = vec![("MAF".to_string(), rows.iter().map(|&r| geno.maf[r]).collect())];
    for c in 0..k { cols.push((ld_names[c].clone(), rows.iter().map(|&r| ln[r * k + c]).collect())); }
    log.log(&show::describe_table(&cols));
    log.log("");
    log.log("MAF/LD Score Correlation Matrix");
    log.log(&show::corr_table(&cols));
    if n_annot > 1 {
        log.log("\nLD Score Matrix Condition Number");
        let nr = rows.len();
        let mut mat = Vec::with_capacity(nr * k);
        for &r in &rows { mat.extend_from_slice(&ln[r * k..(r + 1) * k]); }
        let cond_num = fast_numpy::linalg::cond(&mat, nr, k).map_err(crate::jackknife::linalg_err)?;
        log.log(&crate::regress::s1(cond_num));
        if cond_num > 10000.0 { log.log("WARNING: ill-conditioned LD Score Matrix!"); }
    }
    if let Some(am) = &annot {
        let names: Vec<String> = am.names.clone().unwrap_or_else(|| vec!["0".to_string()]);
        let acols: Vec<(String, Vec<f64>)> = (0..am.n_a).map(|c| (names[c].clone(), (0..am.m()).map(|r| am.d[r * am.n_a + c]).collect())).collect();
        log.log("\nAnnotation Correlation Matrix");
        log.log(&show::corr_table(&acols));
        log.log("\nAnnotation Matrix Column Sums");
        log.log(&show::column_sums(&acols, am.int));
        log.log("\nSummary of Annotation Matrix Row Sums");
        log.log(&show::row_sums_describe(&acols, am.int));
    }
    let _ = pairwise_sum;
    Ok(())
}
