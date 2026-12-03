// SPDX-License-Identifier: GPL-3.0-or-later
// Part of ldsc_fast (https://github.com/fast-genetics/ldsc_fast). See LICENSE and THIRD_PARTY.md.
//! Tables as the original holds them (pandas data frames): typed columns read from text.
//! The reading is pandas' own (`fast_pandas::io`): its tokenizer, its type inference and its
//! number parser, which is not correctly rounded.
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
    /// The rows `idx` of a table that is given up: nothing is copied when all rows stay in their order.
    pub fn into_rows(self, idx: &[usize]) -> Table { if idx.len() == self.nrow() && idx.iter().enumerate().all(|(k, &i)| k == i) { self } else { self.take(idx) } }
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

fn py_class(c: &fast_pandas::io::ErrorClass) -> &'static str {
    use fast_pandas::io::ErrorClass::*;
    match c { ParserError => "pandas.errors.ParserError", EmptyDataError => "pandas.errors.EmptyDataError", ValueError => "ValueError", UnicodeDecodeError => "UnicodeDecodeError", _ => "NotImplementedError" }
}
fn convert(f: fast_pandas::io::Frame) -> Table {
    use fast_pandas::io::{Column, Obj};
    let cols = f.cols.into_iter().map(|c| match c {
        Column::Int(v) => Col::Int(v),
        Column::UInt(v) => Col::Float(v.into_iter().map(|x| x as f64).collect()),
        Column::Float(v) => Col::Float(v),
        Column::Bool(v) => Col::Str(v.into_iter().map(|b| Some(if b { "True".to_string() } else { "False".to_string() })).collect()),
        Column::Obj(v) => Col::Str(v.into_iter().map(|o| match o {
            Obj::Str(s) => Some(s),
            Obj::Float(x) if x.is_nan() => None,
            Obj::Float(x) => Some(fast_numpy::text::repr_float(x)),
            Obj::Int(x) => Some(x.to_string()),
            Obj::UInt(x) => Some(x.to_string()),
            Obj::Bool(b) => Some(if b { "True".to_string() } else { "False".to_string() }),
        }).collect()),
    }).collect();
    Table { names: f.names, cols }
}
fn options(o: &ReadOpts) -> fast_pandas::io::ReadOptions {
    use fast_pandas::io::{Dtype, Header, ReadOptions, Sep, Usecols};
    let mut dtype: Vec<(String, Dtype)> = o.as_str.iter().map(|n| (n.clone(), Dtype::Str)).collect();
    dtype.extend(o.as_float.iter().map(|n| (n.clone(), Dtype::Float64)));
    ReadOptions {
        sep: match o.sep { Some(c) => Sep::Char(c as u8), None => Sep::Whitespace },
        header: if o.header { Header::Row0 } else { Header::None },
        names: o.names.clone(),
        usecols: match (&o.usecols, &o.usecols_pos) { (Some(n), _) => Some(Usecols::Names(n.clone())), (_, Some(p)) => Some(Usecols::Positions(p.clone())), _ => None },
        na_values: if o.na_values.is_empty() { None } else { Some(o.na_values.clone()) },
        dtype,
        low_memory: true,
    }
}

/// `pandas.read_csv` of an already decompressed text, through fast_pandas::io: the
/// tokenizer, the types and the numbers of pandas.
pub fn parse_table(bytes: &[u8], o: &ReadOpts) -> PyResult<Table> {
    let t0 = std::time::Instant::now();
    let r = fast_pandas::io::read_csv(bytes, &options(o));
    let t1 = std::time::Instant::now();
    let r = r.map(convert).map_err(|e| format!("{}: {}", py_class(&e.class), e.message));
    if std::env::var("LDSC_FAST_PROFILE").is_ok() { eprintln!("profile:   read_csv {:.3} s, convert {:.3} s, {} bytes", (t1 - t0).as_secs_f64(), t1.elapsed().as_secs_f64(), bytes.len()); }
    r
}
/// `pandas.read_csv(..., iterator=True, chunksize=n)`: the chunks, each with its own types.
pub fn parse_chunks(bytes: &[u8], o: &ReadOpts, chunksize: usize) -> PyResult<Vec<Table>> {
    let it = fast_pandas::io::read_csv_chunks(bytes, &options(o), chunksize).map_err(|e| format!("{}: {}", py_class(&e.class), e.message))?;
    let mut out = Vec::new();
    for c in it { out.push(convert(c.map_err(|e| format!("{}: {}", py_class(&e.class), e.message))?)); }
    Ok(out)
}
pub fn read_table(path: &str, o: &ReadOpts) -> PyResult<Table> {
    let b = read_bytes(path).map_err(|e| no_file(path, &e))?;
    parse_table(&b, o)
}
