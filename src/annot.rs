// SPDX-License-Identifier: GPL-3.0-or-later
// Part of ldsc_fast (https://github.com/fast-genetics/ldsc_fast). See LICENSE and THIRD_PARTY.md.
//! `make_annot.py` of the original: an annotation file for the SNPs of a .bim file from a BED
//! file of regions or from a set of genes. The original calls bedtools (sort, merge,
//! intersect) through pybedtools; the three operations are done here on half-open intervals, with bedtools' rule for zero-width records.
use crate::args::Args;
use crate::l2::{key, write_gz, write_text, Key};
use crate::tbl::{read_table, Col, ReadOpts};
use crate::PyResult;
use std::collections::HashMap;

type Interval = (String, i64, i64);

/// `bedtools sort` then, unless `nomerge`, `bedtools merge`. The sort is by chromosome and start
/// only (ties keep the order of the file). Ordinary intervals that overlap or touch become one.
/// A zero-width record (start == end, an insertion) counts as (start-1, end+1) when bedtools
/// decides whether it joins its neighbour; a cluster of several records runs from the start of
/// its first member to the largest end, and a record that stands alone keeps its coordinates.
/// Returns the intervals and, where a cluster starts at -1 (a zero-width record at 0 came first),
/// the chromosome: bedtools stops there ("Unable to add record to tree").
fn sort_merge(mut v: Vec<Interval>, merge: bool) -> (Vec<Interval>, Option<String>) {
    v.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
    if !merge { return (v, None); }
    // (chromosome, primed start, primed end, members, the record itself)
    let mut cl: Vec<(String, i64, i64, usize, Interval)> = Vec::new();
    for iv in v {
        let (ps, pe) = if iv.1 == iv.2 { (iv.1 - 1, iv.2 + 1) } else { (iv.1, iv.2) };
        match cl.last_mut() {
            Some(last) if last.0 == iv.0 && ps <= last.2 => { if pe > last.2 { last.2 = pe; } last.3 += 1; }
            _ => cl.push((iv.0.clone(), ps, pe, 1, iv)),
        }
    }
    let bad = cl.iter().find(|c| c.3 > 1 && c.1 < 0).map(|c| c.0.clone());
    (cl.into_iter().map(|c| if c.3 > 1 { (c.0, c.1, c.2) } else { c.4 }).collect(), bad)
}

fn read_bed(path: &str) -> PyResult<Vec<Interval>> {
    let b = crate::tbl::read_bytes(path).map_err(|e| crate::tbl::no_file(path, &e))?;
    let mut v = Vec::new();
    for line in String::from_utf8_lossy(&b).lines() {
        if line.is_empty() || line.starts_with('#') || line.starts_with("track") || line.starts_with("browser") { continue; }
        let f: Vec<&str> = line.split('\t').collect();
        let f: Vec<&str> = if f.len() >= 3 { f } else { line.split_whitespace().collect() };
        if f.len() < 3 { return Err(format!("pybedtools.helpers.BEDToolsError: malformed BED entry: {line}")); }
        let num = |s: &str| s.trim().parse::<i64>().map_err(|_| format!("pybedtools.helpers.BEDToolsError: malformed BED entry: {line}"));
        v.push((f[0].to_string(), num(f[1])?, num(f[2])?));
    }
    Ok(v)
}

fn zero_at_0(chrom: &str, file: &str) -> String {
    format!("pybedtools.helpers.BEDToolsError: bedtools cannot index a zero-width record at position 0 on {chrom} in {file} (\"Unable to add record to tree\"); remove it or move it to position 1")
}

pub fn run(a: &Args) -> PyResult<()> {
    let bed: Vec<Interval> = if let Some(gs) = a.str("--gene-set-file") {
        println!("making gene set bed file");
        let genes = read_table(gs, &ReadOpts { names: Some(vec!["GENE".into()]), sep: Some(','), ..Default::default() })?;
        let all = read_table(a.str("--gene-coord-file").unwrap(), &ReadOpts { header: true, ..Default::default() })?;
        let window = a.int("--windowsize").ok_or("TypeError: unsupported operand type(s) for -: 'int' and 'NoneType'")?;
        let g = all.col("GENE");
        let mut pos: HashMap<Key, Vec<usize>> = HashMap::new();
        for i in 0..all.nrow() { pos.entry(key(g, i)).or_default().push(i); }
        let (chr, start, end) = (all.col("CHR"), all.col("START").f64s(), all.col("END").f64s());
        let mut v = Vec::new();
        for i in 0..genes.nrow() {
            if let Some(js) = pos.get(&key(&genes.cols[0], i)) {
                for &j in js {
                    let s = (start[j] as i64 - window).max(1);
                    let c = chr.text(j);
                    v.push((format!("chr{}", c.trim_start_matches(['c', 'h', 'r'])), s - 1, end[j] as i64 + window));
                }
            }
        }
        sort_merge(v, true).0
    } else {
        let f = a.str("--bed-file").ok_or("ValueError: need a --bed-file or a --gene-set-file")?;
        let (v, bad) = sort_merge(read_bed(f)?, !a.flag("--nomerge"));
        if let Some(c) = bad { return Err(zero_at_0(&c, f)); }
        v
    };
    println!("making annot file");
    let bimfile = a.str("--bimfile").ok_or("ValueError: Invalid file path or buffer object type: <class 'NoneType'>")?;
    let bim = read_table(bimfile, &ReadOpts { usecols_pos: Some(vec![0, 1, 2, 3]), names: Some(["CHR", "SNP", "CM", "BP"].iter().map(|s| s.to_string()).collect()), ..Default::default() })?;
    let bp: Vec<i64> = match bim.col("BP") { Col::Int(v) => v.clone(), c => c.f64s().iter().map(|&x| x as i64).collect() };
    // bedtools intersect stops on a zero-width record at 0, whether or not a SNP is near it
    if let Some(f) = a.str("--bed-file") {
        if let Some(iv) = bed.iter().find(|iv| iv.1 == 0 && iv.2 == 0) { return Err(zero_at_0(&iv.0, f)); }
    }
    let mut by_chr: HashMap<&str, Vec<(i64, i64)>> = HashMap::new();
    for iv in &bed { by_chr.entry(iv.0.as_str()).or_default().push((iv.1, iv.2)); }
    // bedtools intersect: one line per SNP and overlapping interval, in the order of the SNPs
    let mut hits: Vec<i64> = Vec::new();
    for i in 0..bim.nrow() {
        let c = format!("chr{}", bim.col("CHR").text(i));
        if let Some(list) = by_chr.get(c.as_str()) { for &(s, e) in list {
            // a zero-width record marks the SNP before it (BP = s) and the one after it (BP = s + 1)
            if if s == e { s <= bp[i] && bp[i] <= s + 1 } else { s < bp[i] && e > bp[i] - 1 } { hits.push(bp[i]); }
        } }
    }
    // pandas.merge(df_bim, df_int, how='left', on='BP'): every SNP once per hit with its position
    let mut count: HashMap<i64, usize> = HashMap::new();
    for h in &hits { *count.entry(*h).or_insert(0) += 1; }
    let mut text = String::from("ANNOT\n");
    for &p in &bp { match count.get(&p) { Some(&k) => { for _ in 0..k { text.push_str("1\n"); } } None => text.push_str("0\n") } }
    let out = a.str("--annot-file").ok_or("AttributeError: 'NoneType' object has no attribute 'endswith'")?;
    if out.ends_with(".gz") { write_gz(out, &text) } else { write_text(out, &text) }
}
