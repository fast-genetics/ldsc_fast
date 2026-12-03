// SPDX-License-Identifier: GPL-3.0-or-later
// Part of ldsc_fast (https://github.com/fast-genetics/ldsc_fast). See LICENSE and THIRD_PARTY.md.
//! Tables as the original holds them (pandas data frames): typed columns read from text.
//! TEMPORARY reader: to be replaced by fast_pandas::io (the tokenizer, type inference and
//! number parsing of pandas' read_csv).
use crate::PyResult;
use std::io::Read;

#[derive(Clone, Debug, PartialEq)]
pub enum Col { Int(Vec<i64>), Float(Vec<f64>), Str(Vec<Option<String>>) }
impl Col {
    pub fn len(&self) -> usize { match self { Col::Int(v) => v.len(), Col::Float(v) => v.len(), Col::Str(v) => v.len() } }
    pub fn is_numeric(&self) -> bool { !matches!(self, Col::Str(_)) }
    /// The values as doubles (an integer column converted; a text column is an error of the caller).
    pub fn f64s(&self) -> Vec<f64> { match self { Col::Int(v) => v.iter().map(|&x| x as f64).collect(), Col::Float(v) => v.clone(), Col::Str(_) => panic!("a text column where numbers are needed") } }
    /// One value as Python's `str()` gives it (for keys and for object arrays).
    pub fn text(&self, i: usize) -> String { match self { Col::Int(v) => v[i].to_string(), Col::Float(v) => fast_numpy::text::repr_float(v[i]), Col::Str(v) => v[i].clone().unwrap_or_else(|| "nan".into()) } }
    pub fn is_na(&self, i: usize) -> bool { match self { Col::Int(_) => false, Col::Float(v) => v[i].is_nan(), Col::Str(v) => v[i].is_none() } }
    pub fn take(&self, idx: &[usize]) -> Col { match self { Col::Int(v) => Col::Int(idx.iter().map(|&i| v[i]).collect()), Col::Float(v) => Col::Float(idx.iter().map(|&i| v[i]).collect()), Col::Str(v) => Col::Str(idx.iter().map(|&i| v[i].clone()).collect()) } }
}

#[derive(Clone, Debug, Default)]
pub struct Table { pub names: Vec<String>, pub cols: Vec<Col> }
impl Table {
    pub fn nrow(&self) -> usize { self.cols.first().map(|c| c.len()).unwrap_or(0) }
    pub fn pos(&self, name: &str) -> Option<usize> { self.names.iter().position(|n| n == name) }
    pub fn col(&self, name: &str) -> &Col { &self.cols[self.pos(name).unwrap_or_else(|| panic!("no column {name}"))] }
    pub fn take(&self, idx: &[usize]) -> Table { Table { names: self.names.clone(), cols: self.cols.iter().map(|c| c.take(idx)).collect() } }
    pub fn drop(&mut self, name: &str) { if let Some(k) = self.pos(name) { self.names.remove(k); self.cols.remove(k); } }
    pub fn push(&mut self, name: &str, c: Col) { self.names.push(name.to_string()); self.cols.push(c); }
}

/// The bytes of a file, decompressed by its ending (.gz, .bz2).
pub fn read_bytes(path: &str) -> Result<Vec<u8>, std::io::Error> {
    let raw = std::fs::read(path)?;
    let mut out = Vec::new();
    if path.ends_with(".gz") { flate2::read::MultiGzDecoder::new(&raw[..]).read_to_end(&mut out)?; }
    else if path.ends_with(".bz2") { bzip2::read::MultiBzDecoder::new(&raw[..]).read_to_end(&mut out)?; }
    else { out = raw; }
    Ok(out)
}
pub fn no_file(path: &str, e: &std::io::Error) -> String { format!("FileNotFoundError: [Errno {}] {}: '{path}'", e.raw_os_error().unwrap_or(2), crate::log::os_text(e)) }

#[derive(Clone, Default)]
pub struct ReadOpts {
    pub header: bool,
    pub names: Option<Vec<String>>,
    /// columns to keep, by name
    pub usecols: Option<Vec<String>>,
    /// columns to keep, by position
    pub usecols_pos: Option<Vec<usize>>,
    /// values read as missing besides pandas' own list
    pub na_values: Vec<String>,
    /// columns forced to text
    pub as_str: Vec<String>,
    /// columns forced to float
    pub as_float: Vec<String>,
    /// one separator character instead of runs of whitespace
    pub sep: Option<char>,
}

const NA_DEFAULT: [&str; 17] = ["", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan", "1.#IND", "1.#QNAN", "<NA>", "N/A", "NA", "NULL", "NaN", "None", "n/a"];
fn is_na(t: &str, extra: &[String]) -> bool { NA_DEFAULT.contains(&t) || t == "nan" || t == "null" || extra.iter().any(|e| e == t) }

fn infer(tokens: Vec<String>, extra: &[String], force: u8) -> Col {
    if force == 1 { return Col::Str(tokens.into_iter().map(|t| if is_na(&t, extra) { None } else { Some(t) }).collect()); }
    if force == 0 && tokens.iter().all(|t| t.parse::<i64>().is_ok() && !t.starts_with('+')) && !tokens.is_empty() { return Col::Int(tokens.iter().map(|t| t.parse().unwrap()).collect()); }
    let fl: Option<Vec<f64>> = tokens.iter().map(|t| if is_na(t, extra) { Some(f64::NAN) } else { match t.to_ascii_lowercase().as_str() { "inf" | "+inf" | "infinity" => Some(f64::INFINITY), "-inf" | "-infinity" => Some(f64::NEG_INFINITY), _ => if t.bytes().all(|c| c.is_ascii_digit() || b"+-.eE".contains(&c)) { t.parse::<f64>().ok() } else { None } } }).collect();
    match fl { Some(v) => Col::Float(v), None => Col::Str(tokens.into_iter().map(|t| if is_na(&t, extra) { None } else { Some(t) }).collect()) }
}

/// `pandas.read_csv(path, sep='\s+', ...)` of an already decompressed text.
pub fn parse_table(text: &str, o: &ReadOpts) -> PyResult<Table> {
    let split = |l: &str| -> Vec<String> { match o.sep { Some(c) => l.split(c).map(|s| s.to_string()).collect(), None => l.split_whitespace().map(|s| s.to_string()).collect() } };
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let mut rows: Vec<Vec<String>> = Vec::new();
    let mut names: Vec<String> = Vec::new();
    if o.header { match lines.next() { Some(h) => names = split(h), None => return Err("pandas.errors.EmptyDataError: No columns to parse from file".into()) } }
    for l in lines { rows.push(split(l)); }
    let ncol = if o.header { names.len() } else { rows.first().map(|r| r.len()).unwrap_or(0) };
    if !o.header { names = (0..ncol).map(|i| i.to_string()).collect(); }
    let keep: Vec<usize> = if let Some(u) = &o.usecols {
        let missing: Vec<&String> = u.iter().filter(|n| !names.contains(n)).collect();
        if !missing.is_empty() { return Err(format!("ValueError: Usecols do not match columns, columns expected but not found: [{}]", missing.iter().map(|m| format!("'{m}'")).collect::<Vec<_>>().join(", "))); }
        (0..ncol).filter(|&i| u.contains(&names[i])).collect()
    } else if let Some(u) = &o.usecols_pos { (0..ncol).filter(|i| u.contains(i)).collect() } else { (0..ncol).collect() };
    let mut t = Table::default();
    for (k, &i) in keep.iter().enumerate() {
        let name = match &o.names { Some(n) => n[k].clone(), None => names[i].clone() };
        let tokens: Vec<String> = rows.iter().map(|r| r.get(i).cloned().unwrap_or_default()).collect();
        let force = if o.as_str.contains(&name) { 1 } else if o.as_float.contains(&name) { 2 } else { 0 };
        let col = infer(tokens, &o.na_values, force);
        if force == 2 { if let Col::Str(v) = &col { let bad = v.iter().flatten().next().cloned().unwrap_or_default(); return Err(format!("ValueError: could not convert string to float: '{bad}'")); } }
        t.push(&name, col);
    }
    Ok(t)
}
pub fn read_table(path: &str, o: &ReadOpts) -> PyResult<Table> {
    let b = read_bytes(path).map_err(|e| no_file(path, &e))?;
    parse_table(&String::from_utf8_lossy(&b), o)
}
