// SPDX-License-Identifier: GPL-3.0-or-later
// Part of ldsc_fast (https://github.com/fast-genetics/ldsc_fast). See LICENSE and THIRD_PARTY.md.
//! `munge_sumstats.py` of the original: GWAS summary statistics of many layouts to the
//! .sumstats format (SNP, A1, A2, Z, N), with its filters and its log.
use crate::args::Args;
use crate::l2::{key, write_gz, Key};
use crate::log::Logger;
use crate::tbl::{parse_chunks, read_bytes, read_table, Col, ReadOpts, Table};
use crate::{traceback, PyResult};
use fast_numpy::text::{fixed, np_round, repr_float};
use fast_pandas::stats;
use std::io::Write;

const NULL_VALUES: [(&str, i64); 4] = [("LOG_ODDS", 0), ("BETA", 0), ("OR", 1), ("Z", 0)];
const DEFAULT_CNAMES: [(&str, &str); 55] = [
    ("SNP", "SNP"), ("MARKERNAME", "SNP"), ("SNPID", "SNP"), ("RS", "SNP"), ("RSID", "SNP"), ("RS_NUMBER", "SNP"), ("RS_NUMBERS", "SNP"),
    ("NSTUDY", "NSTUDY"), ("N_STUDY", "NSTUDY"), ("NSTUDIES", "NSTUDY"), ("N_STUDIES", "NSTUDY"),
    ("P", "P"), ("PVALUE", "P"), ("P_VALUE", "P"), ("PVAL", "P"), ("P_VAL", "P"), ("GC_PVALUE", "P"),
    ("A1", "A1"), ("ALLELE1", "A1"), ("ALLELE_1", "A1"), ("EFFECT_ALLELE", "A1"), ("REFERENCE_ALLELE", "A1"), ("INC_ALLELE", "A1"), ("EA", "A1"),
    ("A2", "A2"), ("ALLELE2", "A2"), ("ALLELE_2", "A2"), ("OTHER_ALLELE", "A2"), ("NON_EFFECT_ALLELE", "A2"), ("DEC_ALLELE", "A2"), ("NEA", "A2"),
    ("N", "N"), ("NCASE", "N_CAS"), ("CASES_N", "N_CAS"), ("N_CASE", "N_CAS"), ("N_CASES", "N_CAS"), ("N_CONTROLS", "N_CON"), ("N_CAS", "N_CAS"), ("N_CON", "N_CON"),
    ("NCONTROL", "N_CON"), ("CONTROLS_N", "N_CON"), ("N_CONTROL", "N_CON"), ("WEIGHT", "N"),
    ("ZSCORE", "Z"), ("Z-SCORE", "Z"), ("GC_ZSCORE", "Z"), ("Z", "Z"), ("OR", "OR"), ("B", "BETA"), ("BETA", "BETA"), ("LOG_ODDS", "LOG_ODDS"), ("EFFECTS", "BETA"), ("EFFECT", "BETA"),
    ("SIGNED_SUMSTAT", "SIGNED_SUMSTAT"), ("INFO", "INFO"),
];
const MORE_CNAMES: [(&str, &str); 5] = [("EAF", "FRQ"), ("FRQ", "FRQ"), ("MAF", "FRQ"), ("FRQ_U", "FRQ"), ("F_U", "FRQ")];
fn describe(c: &str) -> &'static str {
    match c {
        "SNP" => "Variant ID (e.g., rs number)", "P" => "p-Value", "A1" => "Allele 1, interpreted as ref allele for signed sumstat.", "A2" => "Allele 2, interpreted as non-ref allele for signed sumstat.",
        "N" => "Sample size", "N_CAS" => "Number of cases", "N_CON" => "Number of controls", "Z" => "Z-score (0 --> no effect; above 0 --> A1 is trait/risk increasing)",
        "OR" => "Odds ratio (1 --> no effect; above 1 --> A1 is risk increasing)", "BETA" => "[linear/logistic] regression coefficient (0 --> no effect; above 0 --> A1 is trait/risk increasing)",
        "LOG_ODDS" => "Log odds ratio (0 --> no effect; above 0 --> A1 is risk increasing)", "INFO" => "INFO score (imputation quality; higher --> better imputation)", "FRQ" => "Allele frequency",
        "SIGNED_SUMSTAT" => "Directional summary statistic as specified by --signed-sumstats.", "NSTUDY" => "Number of studies in which the SNP was genotyped.", _ => "",
    }
}
const NUMERIC_COLS: [&str; 12] = ["P", "N", "N_CAS", "N_CON", "Z", "OR", "BETA", "LOG_ODDS", "INFO", "FRQ", "SIGNED_SUMSTAT", "NSTUDY"];
fn clean_header(h: &str) -> String { h.to_uppercase().replace('-', "_").replace('.', "_").replace('\n', "") }
fn py_repr(s: &str) -> String { if s.contains('\'') && !s.contains('"') { format!("\"{s}\"") } else { format!("'{}'", s.replace('\\', "\\\\").replace('\'', "\\'")) } }
fn complement(c: u8) -> u8 { match c { b'A' => b'T', b'T' => b'A', b'C' => b'G', b'G' => b'C', x => x } }
fn valid_snp(a: &[u8]) -> bool { a.len() == 2 && a.iter().all(|c| b"ACGT".contains(c)) && a[0] != a[1] && a[0] != complement(a[1]) }
fn match_alleles(x: &str) -> bool {
    let b = x.as_bytes();
    if b.len() != 4 || !valid_snp(&b[0..2]) || !valid_snp(&b[2..4]) { return false; }
    (b[0] == b[2] && b[1] == b[3]) || (b[0] == complement(b[2]) && b[1] == complement(b[3])) || (b[0] == b[3] && b[1] == b[2]) || (b[0] == complement(b[3]) && b[1] == complement(b[2]))
}

/// Where the lines of a table start; empty lines are left out, as the reader leaves them out.
fn line_starts(b: &[u8]) -> Vec<usize> {
    let (mut out, mut s) = (Vec::new(), 0usize);
    while s < b.len() {
        let e = b[s..].iter().position(|&c| c == b'\n').map(|k| s + k).unwrap_or(b.len());
        if b[s..e].iter().any(|c| !c.is_ascii_whitespace()) { out.push(s); }
        s = e + 1;
    }
    out
}
/// The base-10 logarithm of field number `field` of the line that starts `b`, when the field is a
/// positive number too small for a double (such as `3.98e-1006`); `None` for anything else.
fn log10_of_field(b: &[u8], field: usize) -> Option<f64> {
    let line = &b[..b.iter().position(|&c| c == b'\n').unwrap_or(b.len())];
    let t = std::str::from_utf8(line).ok()?.split_whitespace().nth(field)?;
    if t.parse::<f64>().ok()? != 0.0 { return None; }
    let (m, e) = t.split_once(['e', 'E'])?;
    let (m, e) = (m.parse::<f64>().ok()?, e.parse::<i64>().ok()?);
    if !(m > 0.0 && m.is_finite()) { return None; }
    let l = m.log10() + e as f64;
    if l < -300.0 { Some(l) } else { None }
}
/// The natural logarithm of the two-sided p-value of a large |Z| (above 37).
pub fn ln_2q(z: f64) -> f64 {
    let w = 1.0 / (z * z);
    let series = 1.0 - w * (1.0 - 3.0 * w * (1.0 - 5.0 * w * (1.0 - 7.0 * w * (1.0 - 9.0 * w))));
    std::f64::consts::LN_2 - 0.5 * z * z - 0.5 * (2.0 * std::f64::consts::PI).ln() - z.ln() + series.ln()
}
/// |Z| of a two-sided p-value given as its base-10 logarithm, for p-values below the range of
/// a double: the solution of ln(2 Q(z)) = ln p, with the tail Q of the normal distribution
/// from its asymptotic series (z is above 37 here, where six terms are exact to a double).
fn z_of_log10_p(l: f64) -> f64 {
    let target = l * std::f64::consts::LN_10;
    let mut z = (-2.0 * target).sqrt();
    for _ in 0..50 { let d = (ln_2q(z) - target) / (z + 1.0 / z); z += d; if d.abs() < 1e-14 * z { break; } }
    z
}

/// An ordered map, as a Python dict keeps its keys.
#[derive(Default, Clone)]
struct Dict(Vec<(String, String)>);
impl Dict {
    fn get(&self, k: &str) -> Option<&String> { self.0.iter().find(|(a, _)| a == k).map(|(_, v)| v) }
    fn set(&mut self, k: &str, v: &str) { match self.0.iter_mut().find(|(a, _)| a == k) { Some(e) => e.1 = v.to_string(), None => self.0.push((k.to_string(), v.to_string())) } }
    fn has_value(&self, v: &str) -> bool { self.0.iter().any(|(_, x)| x == v) }
    fn count_value(&self, v: &str) -> usize { self.0.iter().filter(|(_, x)| x == v).count() }
    fn remove(&mut self, k: &str) { self.0.retain(|(a, _)| a != k); }
}

fn concat(mut parts: Vec<Table>) -> PyResult<Table> {
    if parts.is_empty() { return Err("ValueError: No objects to concatenate".into()); }
    let mut out = parts.remove(0);
    for t in parts {
        for (ca, cb) in out.cols.iter_mut().zip(t.cols) {
            *ca = match (std::mem::replace(ca, Col::Int(Vec::new())), cb) {
                (Col::Int(mut x), Col::Int(y)) => { x.extend(y); Col::Int(x) }
                (Col::Str(mut x), Col::Str(y)) => { x.extend(y); Col::Str(x) }
                (x, y) if x.is_numeric() && y.is_numeric() => { let mut v = x.f64s(); v.extend(y.f64s()); Col::Float(v) }
                (x, y) => { let f = |c: &Col| -> Vec<Option<String>> { (0..c.len()).map(|i| if c.is_na(i) { None } else { Some(c.text(i)) }).collect() }; let mut v = f(&x); v.extend(f(&y)); Col::Str(v) }
            };
        }
    }
    Ok(out)
}

pub fn run(a: &Args) -> i32 {
    let out = match a.str("--out") { Some(o) => o.to_string(), None => { eprintln!("{}", traceback("ValueError: The --out flag is required.")); return 1; } };
    let mut log = match Logger::new(&format!("{out}.log")) { Ok(l) => l, Err(e) => { eprintln!("FileNotFoundError: {e}"); return 1; } };
    let r = munge(a, &out, &mut log);
    let status = match r {
        Ok(()) => 0,
        Err(e) => { log.log("\nERROR converting summary statistics:\n"); log.log(&traceback(&e)); eprintln!("{}", traceback(&e)); 1 }
    };
    log.log(&format!("\nConversion finished at {}", crate::log::ctime()));
    let t = log.seconds();
    log.log(&format!("Total time elapsed: {}", crate::log::sec_to_str(t)));
    status
}

static T0: std::sync::OnceLock<std::time::Instant> = std::sync::OnceLock::new();
/// With LDSC_FAST_PROFILE set: the time since the start, at a named point.
fn lap(name: &str) { if std::env::var("LDSC_FAST_PROFILE").is_ok() { eprintln!("profile: {name} at {:.2} s", T0.get_or_init(std::time::Instant::now).elapsed().as_secs_f64()); } }
fn munge(a: &Args, out: &str, log: &mut Logger) -> PyResult<()> {
    lap("start");
    let sumstats = a.str("--sumstats").ok_or("ValueError: The --sumstats flag is required.")?;
    if a.flag("--no-alleles") && a.truthy("--merge-alleles") { return Err("ValueError: --no-alleles and --merge-alleles are not compatible.".into()); }
    if a.flag("--daner") && a.flag("--daner-n") { return Err("ValueError: --daner and --daner-n are not compatible. Use --daner for sample size from FRQ_A/FRQ_U headers, use --daner-n for values from Nca/Nco columns".into()); }
    log.log(&a.call_header("munge_sumstats.py", &crate::log::masthead()));
    // read_header
    let bytes = read_bytes(sumstats).map_err(|e| crate::tbl::no_file(sumstats, &e))?;
    lap("bytes read");
    let text = String::from_utf8_lossy(&bytes);
    let file_cnames: Vec<String> = text.lines().next().unwrap_or("").split_whitespace().map(|s| s.to_string()).collect();
    // parse_flag_cnames
    let mut flag_cnames = Dict::default();
    for (flag, name) in [("--nstudy", "NSTUDY"), ("--snp", "SNP"), ("--N-col", "N"), ("--N-cas-col", "N_CAS"), ("--N-con-col", "N_CON"), ("--a1", "A1"), ("--a2", "A2"), ("--p", "P"), ("--frq", "FRQ"), ("--info", "INFO")] {
        if let Some(v) = a.str(flag) { flag_cnames.set(&clean_header(v), name); }
    }
    if a.truthy("--info-list") { for x in a.str("--info-list").unwrap().split(',') { flag_cnames.set(&clean_header(x), "INFO"); } }
    let mut signed_null: Option<(f64, bool)> = None;
    if a.truthy("--signed-sumstats") {
        let parts: Vec<&str> = a.str("--signed-sumstats").unwrap().split(',').collect();
        let mut bad = |e: String| { log.log("The argument to --signed-sumstats should be column header comma number."); e };
        if parts.len() != 2 { let e = if parts.len() < 2 { format!("ValueError: not enough values to unpack (expected 2, got {})", parts.len()) } else { "ValueError: too many values to unpack (expected 2)".to_string() }; return Err(bad(e)); }
        let v = parts[1].trim().parse::<f64>().map_err(|_| bad(format!("ValueError: could not convert string to float: '{}'", parts[1])))?;
        signed_null = Some((v, false));
        flag_cnames.set(&clean_header(parts[0]), "SIGNED_SUMSTAT");
    }
    let ignore: Vec<String> = if a.truthy("--ignore") { a.str("--ignore").unwrap().split(',').map(clean_header).collect() } else { Vec::new() };
    let is_null = |v: &str| NULL_VALUES.iter().any(|(k, _)| *k == v);
    let drop_signed = !a.is_none("--signed-sumstats") || a.flag("--a1-inc");
    // get_cname_map
    let mut cname_map = Dict::default();
    for (k, v) in &flag_cnames.0 { if !ignore.contains(k) { cname_map.set(k, v); } }
    for (k, v) in DEFAULT_CNAMES.iter().chain(MORE_CNAMES.iter()) {
        if drop_signed && is_null(v) { continue; }
        if !ignore.iter().any(|i| i == k) && flag_cnames.get(k).is_none() { cname_map.set(k, v); }
    }
    let (mut n_cas, mut n_con) = (a.float("--N-cas"), a.float("--N-con"));
    let first = |prefix: &str| file_cnames.iter().find(|x| x.starts_with(prefix)).cloned().ok_or_else(|| "IndexError: list index out of range".to_string());
    if a.flag("--daner") {
        let (frq_u, frq_a) = (first("FRQ_U_")?, first("FRQ_A_")?);
        let num = |s: &str| s[6..].parse::<f64>().map_err(|_| format!("ValueError: could not convert string to float: '{}'", &s[6..]));
        let (ca, co) = (num(&frq_a)?, num(&frq_u)?);
        log.log(&format!("Inferred that N_cas = {}, N_con = {} from the FRQ_[A/U] columns.", repr_float(ca), repr_float(co)));
        n_cas = Some(ca); n_con = Some(co);
        cname_map.set(&frq_u, "FRQ");
    }
    if a.flag("--daner-n") {
        let frq_u = first("FRQ_U_")?;
        cname_map.set(&frq_u, "FRQ");
        if !file_cnames.iter().any(|x| x == "Nca") { return Err(crate::chain("ValueError: 'Nca' is not in list", "ValueError: Could not find Nca column expected for daner-n format")); }
        if !file_cnames.iter().any(|x| x == "Nco") { return Err(crate::chain("ValueError: 'Nco' is not in list", "ValueError: Could not find Nco column expected for daner-n format")); }
        cname_map.set("NCA", "N_CAS");
        cname_map.set("NCO", "N_CON");
    }
    let mut cname_translation = Dict::default();
    for x in &file_cnames { if let Some(v) = cname_map.get(&clean_header(x)) { cname_translation.set(x, v); } }
    println!("{{{}}}", cname_translation.0.iter().map(|(k, v)| format!("{}: {}", py_repr(k), py_repr(v))).collect::<Vec<_>>().join(", "));
    let cname_description: Vec<(String, &str)> = cname_translation.0.iter().map(|(k, v)| (k.clone(), describe(v))).collect();
    let sign_cname: String;
    if a.is_none("--signed-sumstats") && !a.flag("--a1-inc") {
        let sign_cnames: Vec<String> = cname_translation.0.iter().filter(|(_, v)| is_null(v)).map(|(k, _)| k.clone()).collect();
        if sign_cnames.len() > 1 { return Err("ValueError: Too many signed sumstat columns. Specify which to ignore with the --ignore flag.".into()); }
        if sign_cnames.is_empty() { return Err("ValueError: Could not find a signed summary statistic column.".into()); }
        sign_cname = sign_cnames[0].clone();
        let v = NULL_VALUES.iter().find(|(k, _)| k == cname_translation.get(&sign_cname).unwrap()).unwrap().1;
        signed_null = Some((v as f64, true));
        cname_translation.set(&sign_cname, "SIGNED_SUMSTAT");
    } else { sign_cname = "SIGNED_SUMSTATS".into(); }
    let req: &[&str] = if !a.flag("--a1-inc") { &["SNP", "P", "SIGNED_SUMSTAT"] } else { &["SNP", "P"] };
    for c in req { if !cname_translation.has_value(c) { return Err(format!("ValueError: Could not find {c} column.")); } }
    // the body of the original's loop over the columns runs for the first one and returns
    let field = match cname_translation.0.first() { Some(f) => f.0.clone(), None => return Ok(()) };
    let numk = file_cnames.iter().filter(|x| **x == field).count();
    if numk > 1 { return Err(format!("ValueError: Found {numk} columns named {field}")); }
    let head = cname_translation.0.last().unwrap().1.clone();
    let numc = cname_translation.count_value(&head);
    // correction: several INFO columns are what --info-list is for; the original stops on them
    if numc > 1 && (crate::exact() || head != "INFO") { return Err(format!("ValueError: Found {numc} different {head} columns")); }
    let has = |d: &Dict, v: &str| d.has_value(v);
    if !a.truthy("--N") && !(n_cas.map(|v| v != 0.0).unwrap_or(false) && n_con.map(|v| v != 0.0).unwrap_or(false)) && !has(&cname_translation, "N") && (!has(&cname_translation, "N_CAS") || !has(&cname_translation, "N_CON")) {
        return Err("ValueError: Could not determine N.".into());
    }
    if (has(&cname_translation, "N") || (has(&cname_translation, "N_CAS") && has(&cname_translation, "N_CON"))) && has(&cname_translation, "NSTUDY") {
        let ns: Vec<String> = cname_translation.0.iter().filter(|(_, v)| v == "NSTUDY").map(|(k, _)| k.clone()).collect();
        for x in ns { cname_translation.remove(&x); }
    }
    if !a.flag("--no-alleles") && !(has(&cname_translation, "A1") && has(&cname_translation, "A2")) { return Err("ValueError: Could not find A1/A2 columns.".into()); }
    log.log("Interpreting column names as follows:");
    log.log(&format!("{}\n", cname_description.iter().map(|(x, d)| format!("{x}:\t{d}")).collect::<Vec<_>>().join("\n")));
    let merge_alleles: Option<(Table, Vec<String>)> = if a.truthy("--merge-alleles") {
        let f = a.str("--merge-alleles").unwrap();
        log.log(&format!("Reading list of SNPs for allele merge from {f}"));
        let t = read_table(f, &ReadOpts { header: true, na_values: vec![".".into()], ..Default::default() })?;
        if ["SNP", "A1", "A2"].iter().any(|c| t.pos(c).is_none()) { return Err("ValueError: --merge-alleles must have columns SNP, A1, A2.".into()); }
        log.log(&format!("Read {} SNPs for allele merge.", t.nrow()));
        let ma: Vec<String> = (0..t.nrow()).map(|i| format!("{}{}", t.col("A1").text(i), t.col("A2").text(i)).to_uppercase()).collect();
        Some((t, ma))
    } else { None };
    let signed_cols: Vec<String> = cname_translation.0.iter().filter(|(_, v)| v == "SIGNED_SUMSTAT").map(|(k, _)| k.clone()).collect();
    let chunksize = match a.float("--chunksize") { Some(c) => c as usize, None => 5_000_000 };
    let chunks = parse_chunks(&bytes, &ReadOpts { header: true, usecols: Some(cname_translation.0.iter().map(|(k, _)| k.clone()).collect()), na_values: vec![".".into(), "NA".into()], as_float: signed_cols, ..Default::default() }, chunksize)?;
    // parse_dat
    log.log(&format!("Reading sumstats from {sumstats} into memory {chunksize} SNPs at a time."));
    let (info_min, maf_min) = (a.float("--info-min").unwrap(), a.float("--maf-min").unwrap());
    let merge_keys: Option<crate::l2::FxSet<crate::l2::KeyRef>> = merge_alleles.as_ref().map(|(t, _)| (0..t.nrow()).map(|i| crate::l2::key_ref(t.col("SNP"), i)).collect());
    let (mut tot_snps, mut drops) = (0usize, [0usize; 6]);       // NA, P, INFO, FRQ, A, MERGE
    let mut dat_list: Vec<Table> = Vec::new();
    // correction (default mode): a p-value below the smallest double is read as 0; its size is taken from its text
    let p_field: Option<usize> = if crate::exact() { None } else { cname_translation.0.iter().find(|(_, v)| v == "P").and_then(|(k, _)| file_cnames.iter().position(|c| c == k)) };
    let mut lines: Option<Vec<usize>> = None;
    let mut tiny = 0usize;
    for mut dat in chunks {
        print!(".");
        let _ = std::io::stdout().flush();
        let row0 = tot_snps;
        tot_snps += dat.nrow();
        let old = dat.nrow();
        let keep: Vec<usize> = (0..old).filter(|&i| dat.names.iter().zip(&dat.cols).all(|(n, c)| n == "INFO" || !c.is_na(i))).collect();
        dat = dat.take(&keep);
        drops[0] += old - dat.nrow();
        dat.names = dat.names.iter().map(|n| cname_translation.get(n).cloned().unwrap_or_else(|| n.clone())).collect();
        let wrong: Vec<String> = dat.names.iter().zip(&dat.cols).filter(|(n, c)| NUMERIC_COLS.contains(&n.as_str()) && !c.is_numeric()).map(|(n, _)| py_repr(n)).collect();
        if !wrong.is_empty() { return Err(format!("ValueError: Columns [{}] are expected to be numeric", wrong.join(", "))); }
        if let (Some(field), Some(kp)) = (p_field, dat.pos("P")) {
            if let Col::Float(p) = &mut dat.cols[kp] {
                for i in 0..p.len() {
                    if p[i] < 0.0 { p[i] = f64::NAN; }
                    else if p[i] == 0.0 {
                        let starts = lines.get_or_insert_with(|| line_starts(&bytes));
                        if let Some(l) = starts.get(row0 + keep[i] + 1).and_then(|&s| log10_of_field(&bytes[s..], field)) { p[i] = l; tiny += 1; }
                    }
                }
            }
        }
        let mut ii = vec![true; dat.nrow()];
        if let Some(keys) = &merge_keys {
            let old = ii.len();
            let snp = dat.col("SNP");
            let m: Vec<usize> = (0..old).filter(|&i| keys.contains(&crate::l2::key_ref(snp, i))).collect();
            drops[5] += old - m.len();
            if m.is_empty() { continue; }
            dat = dat.take(&m);
            ii = vec![true; dat.nrow()];
        }
        let count = |v: &[bool]| v.iter().filter(|&&b| b).count();
        let info_pos: Vec<usize> = (0..dat.names.len()).filter(|&k| dat.names[k] == "INFO").collect();
        if !info_pos.is_empty() {
            let old = count(&ii);
            let cols: Vec<Vec<f64>> = info_pos.iter().map(|&k| dat.cols[k].f64s()).collect();
            let n = dat.nrow();
            let (mut bad, mut ok) = (0usize, vec![false; n]);
            for i in 0..n {
                if cols.iter().any(|c| !c[i].is_nan() && (c[i] > 2.0 || c[i] < 0.0)) { bad += 1; }
                ok[i] = if cols.len() == 1 { cols[0][i] >= info_min } else { let mut s = 0.0f64; for c in &cols { if !c[i].is_nan() { s += c[i]; } } s >= info_min * cols.len() as f64 };
            }
            if bad > 0 { log.log(&format!("WARNING: {bad} SNPs had INFO outside of [0,1.5]. The INFO column may be mislabeled.")); }
            for i in 0..n { ii[i] &= ok[i]; }
            drops[2] += old - count(&ii);
        }
        if let Some(k) = dat.pos("FRQ") {
            let old = count(&ii);
            let frq = dat.cols[k].f64s();
            let bad = frq.iter().filter(|&&f| f < 0.0 || f > 1.0).count();
            if bad > 0 { log.log(&format!("WARNING: {bad} SNPs had FRQ outside of [0,1]. The FRQ column may be mislabeled.")); }
            for i in 0..frq.len() { let f = frq[i]; let jj = f < 0.0 || f > 1.0; let m = f.min(1.0 - f); ii[i] &= m > maf_min && !jj; }
            drops[3] += old - count(&ii);
        }
        let old = count(&ii);
        while let Some(k) = dat.pos("INFO") { dat.names.remove(k); dat.cols.remove(k); }
        if !a.flag("--keep-maf") { dat.drop("FRQ"); }
        let p = dat.col("P").f64s();
        // a negative value is the base-10 logarithm of a p-value below the smallest double (default mode)
        let bad_p = p.iter().filter(|&&x| !((x > 0.0 && x <= 1.0) || (p_field.is_some() && x < 0.0))).count();
        if bad_p > 0 { log.log(&format!("WARNING: {bad_p} SNPs had P outside of (0,1]. The P column may be mislabeled.")); }
        for i in 0..p.len() { ii[i] &= (p[i] > 0.0 && p[i] <= 1.0) || (p_field.is_some() && p[i] < 0.0); }
        let new = count(&ii);
        drops[1] += old - new;
        let old = new;
        if !a.flag("--no-alleles") {
            for c in ["A1", "A2"] { let k = dat.pos(c).unwrap(); if let Col::Str(v) = &mut dat.cols[k] { for x in v.iter_mut() { if let Some(s) = x { *s = s.to_uppercase(); } } } else { return Err("AttributeError: Can only use .str accessor with string values!".into()); } }
            for i in 0..dat.nrow() { let x = format!("{}{}", dat.col("A1").text(i), dat.col("A2").text(i)); ii[i] &= valid_snp(x.as_bytes()); }
            drops[4] += old - count(&ii);
        }
        if count(&ii) == 0 { continue; }
        let keep: Vec<usize> = (0..dat.nrow()).filter(|&i| ii[i]).collect();
        dat_list.push(dat.take(&keep));
    }
    println!(" done");
    let mut dat = concat(dat_list)?;
    let mut msg = format!("Read {tot_snps} SNPs from --sumstats file.\n");
    if merge_alleles.is_some() { msg.push_str(&format!("Removed {} SNPs not in --merge-alleles.\n", drops[5])); }
    msg.push_str(&format!("Removed {} SNPs with missing values.\n", drops[0]));
    msg.push_str(&format!("Removed {} SNPs with INFO <= {}.\n", drops[2], repr_float(info_min)));
    msg.push_str(&format!("Removed {} SNPs with MAF <= {}.\n", drops[3], repr_float(maf_min)));
    msg.push_str(&format!("Removed {} SNPs with out-of-bounds p-values.\n", drops[1]));
    if tiny > 0 { msg.push_str(&format!("Read {tiny} p-values below the smallest double (4.9e-324) from their text; the original removes these SNPs.\n")); }
    msg.push_str(&format!("Removed {} variants that were not SNPs or were strand-ambiguous.\n", drops[4]));
    msg.push_str(&format!("{} SNPs remain.", dat.nrow()));
    log.log(&msg);
    if dat.nrow() == 0 { return Err("ValueError: After applying filters, no SNPs remain.".into()); }
    let old = dat.nrow();
    let keep: Vec<usize> = { let snp = dat.col("SNP"); let mut seen: crate::l2::FxSet<crate::l2::KeyRef> = Default::default(); seen.reserve(old); (0..old).filter(|&i| seen.insert(crate::l2::key_ref(snp, i))).collect() };
    if keep.len() != old { dat = dat.take(&keep); }
    log.log(&format!("Removed {} SNPs with duplicated rs numbers ({} SNPs remain).", old - dat.nrow(), dat.nrow()));
    // process_n
    if dat.pos("N_CAS").is_some() && dat.pos("N_CON").is_some() {
        let (cas, con) = (dat.col("N_CAS").f64s(), dat.col("N_CON").f64s());
        let n: Vec<f64> = cas.iter().zip(&con).map(|(x, y)| x + y).collect();
        let p: Vec<f64> = cas.iter().zip(&n).map(|(x, y)| x / y).collect();
        let nmax = stats::max(&n);
        let at_max: Vec<f64> = (0..n.len()).filter(|&i| n[i] == nmax).map(|i| p[i]).collect();
        let pm = stats::mean(&at_max);
        let nn: Vec<f64> = (0..n.len()).map(|i| n[i] * p[i] / pm).collect();
        match dat.pos("N") { Some(k) => dat.cols[k] = Col::Float(nn), None => dat.push("N", Col::Float(nn)) }
        dat.drop("N_CAS"); dat.drop("N_CON");
    }
    if dat.pos("N").is_some() {
        let nv = dat.col("N").f64s();
        let n_min = match a.float("--n-min") { Some(v) if v != 0.0 => v, _ => stats::quantile(&nv, 0.9) / 1.5 };
        let old = dat.nrow();
        let keep: Vec<usize> = (0..old).filter(|&i| nv[i] >= n_min).collect();
        dat = dat.take(&keep);
        log.log(&format!("Removed {} SNPs with N < {} ({} SNPs remain).", old - dat.nrow(), repr_float(n_min), dat.nrow()));
    } else if dat.pos("NSTUDY").is_some() {
        let int = matches!(dat.col("NSTUDY"), Col::Int(_));
        let nv = dat.col("NSTUDY").f64s();
        let (nstudy_min, as_int) = match a.float("--nstudy-min") { Some(v) if v != 0.0 => (v, false), _ => (stats::max(&nv), int) };
        let old = dat.nrow();
        let keep: Vec<usize> = (0..old).filter(|&i| nv[i] >= nstudy_min).collect();
        dat = dat.take(&keep);
        dat.drop("NSTUDY");
        log.log(&format!("Removed {} SNPs with NSTUDY < {} ({} SNPs remain).", old - dat.nrow(), if as_int { (nstudy_min as i64).to_string() } else { repr_float(nstudy_min) }, dat.nrow()));
    }
    if dat.pos("N").is_none() {
        if a.truthy("--N") { let v = a.float("--N").unwrap(); dat.push("N", Col::Float(vec![v; dat.nrow()])); log.log(&format!("Using N = {}", repr_float(v))); }
        else if n_cas.map(|v| v != 0.0).unwrap_or(false) && n_con.map(|v| v != 0.0).unwrap_or(false) { dat.push("N", Col::Float(vec![n_cas.unwrap() + n_con.unwrap(); dat.nrow()])); }
        else { return Err("ValueError: Cannot determine N. This message indicates a bug.\nN should have been checked earlier in the program.".into()); }
    }
    lap("parsed and filtered");
    // p to z
    let kp = dat.pos("P").unwrap();
    // p-values are printed with a few digits, so the same ones come back many times: each is converted once
    let mut seen: crate::l2::FxMap<u64, f64> = Default::default();
    let mut z: Vec<f64> = dat.cols[kp].f64s().iter().map(|&p| *seen.entry(p.to_bits()).or_insert_with(|| if p < 0.0 && p_field.is_some() { z_of_log10_p(p) } else { fast_scipy::chi2_isf(p, 1.0).sqrt() })).collect();
    drop(seen);
    dat.names[kp] = "Z".into();
    if !a.flag("--a1-inc") {
        let (null, null_int) = signed_null.unwrap();
        let ss = dat.col("SIGNED_SUMSTAT").f64s();
        let m = fast_numpy::stats::median(&ss);
        let null_text = if null_int { (null as i64).to_string() } else { repr_float(null) };
        if (m - null).abs() > 0.1 { return Err(format!("ValueError: WARNING: median value of {sign_cname} is {} (should be close to {null_text}). This column may be mislabeled.", repr_float(np_round(m, 2)))); }
        log.log(&format!("Median value of {sign_cname} was {}, which seems sensible.", repr_float(m)));
        for i in 0..z.len() { z[i] *= if ss[i] < null { -1.0 } else { 1.0 }; }
        dat.cols[kp] = Col::Float(z);
        dat.drop("SIGNED_SUMSTAT");
    } else { dat.cols[kp] = Col::Float(z); }
    lap("z done");
    if let Some((al, ma)) = &merge_alleles {
        // allele_merge: every SNP of the list, in its order, with the statistics where there are any
        let mut pos: std::collections::HashMap<Key, Vec<usize>> = std::collections::HashMap::new();
        for i in 0..dat.nrow() { pos.entry(key(dat.col("SNP"), i)).or_default().push(i); }
        let (mut left, mut right): (Vec<usize>, Vec<Option<usize>>) = (Vec::new(), Vec::new());
        for i in 0..al.nrow() { match pos.get(&key(al.col("SNP"), i)) { Some(js) => { for &j in js { left.push(i); right.push(Some(j)); } } None => { left.push(i); right.push(None); } } }
        let n = left.len();
        let (a1, a2) = (dat.col("A1").clone(), dat.col("A2").clone());
        let present: Vec<bool> = right.iter().map(|r| r.map(|j| !a1.is_na(j)).unwrap_or(false)).collect();
        let matched: Vec<bool> = (0..n).map(|r| present[r] && match_alleles(&format!("{}{}{}", a1.text(right[r].unwrap()), a2.text(right[r].unwrap()), ma[left[r]]))).collect();
        let old = present.iter().filter(|&&b| b).count();
        let n_mismatch = (0..n).filter(|&r| present[r] && !matched[r]).count();
        if n_mismatch < old { log.log(&format!("Removed {n_mismatch} SNPs whose alleles did not match --merge-alleles ({} SNPs remain).", old - n_mismatch)); }
        else { return Err("ValueError: All SNPs have alleles that do not match --merge-alleles.".into()); }
        let mut merged = Table::default();
        merged.push("SNP", al.col("SNP").take(&left));
        for (name, c) in dat.names.iter().zip(&dat.cols) {
            if name == "SNP" { continue; }
            let col = match c {
                Col::Str(v) => Col::Str((0..n).map(|r| if matched[r] { v[right[r].unwrap()].clone() } else { None }).collect()),
                other => { let f = other.f64s(); Col::Float((0..n).map(|r| if matched[r] { f[right[r].unwrap()] } else { f64::NAN }).collect()) }
            };
            merged.push(name, col);
        }
        dat = merged;
    }
    lap("merge done");
    let out_fname = format!("{out}.sumstats");
    let mut print_cols: Vec<usize> = (0..dat.names.len()).filter(|&k| ["SNP", "N", "Z", "A1", "A2"].contains(&dat.names[k].as_str())).collect();
    if a.flag("--keep-maf") { if let Some(k) = dat.pos("FRQ") { print_cols.push(k); } }
    let nonmissing = (0..dat.nrow()).filter(|&i| !dat.col("N").is_na(i)).count();
    log.log(&format!("Writing summary statistics for {} SNPs ({nonmissing} with nonmissing beta) to {out_fname}.gz.", dat.nrow()));
    let mut text = print_cols.iter().map(|&k| dat.names[k].clone()).collect::<Vec<_>>().join("\t");
    text.push('\n');
    for i in 0..dat.nrow() {
        let f: Vec<String> = print_cols.iter().map(|&k| match &dat.cols[k] { Col::Int(v) => v[i].to_string(), Col::Float(v) => if v[i].is_nan() { String::new() } else { fixed(v[i], 3) }, Col::Str(v) => v[i].clone().unwrap_or_default() }).collect();
        text.push_str(&f.join("\t")); text.push('\n');
    }
    lap("text built");
    write_gz(&format!("{out_fname}.gz"), &text)?;
    lap("gz written");
    log.log("\nMetadata:");
    let chisq: Vec<f64> = dat.col("Z").f64s().iter().map(|z| z * z).collect();
    let mean_chisq = stats::mean(&chisq);
    log.log(&format!("Mean chi^2 = {}", repr_float(np_round(mean_chisq, 3))));
    if mean_chisq < 1.02 { log.log("WARNING: mean chi^2 may be too small."); }
    log.log(&format!("Lambda GC = {}", repr_float(np_round(stats::median(&chisq) / 0.4549, 3))));
    log.log(&format!("Max chi^2 = {}", repr_float(np_round(stats::max(&chisq), 3))));
    log.log(&format!("{} Genome-wide significant SNPs (some may have been removed by filtering).", chisq.iter().filter(|&&c| c > 29.0).count()));
    Ok(())
}
