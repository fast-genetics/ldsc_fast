// SPDX-License-Identifier: GPL-3.0-or-later
// Part of ldsc_fast (https://github.com/fast-genetics/ldsc_fast). See LICENSE and THIRD_PARTY.md.
//! The tables pandas prints into the log of the original, through `fast_pandas`.
use crate::regress::{h2_obs_to_liab, Rg};
use crate::PyResult;
use fast_pandas::display::{frame_repr, frame_to_string, series_repr, Cell, Col, Frame, Options};
use fast_pandas::stats::{self, Layout};

/// The options at the point where `ldscore` prints its summaries (`display.max_rows` 200).
fn summary_options() -> Options { let mut o = Options::ldsc(); o.max_rows = 200; o }
fn remove_dtype(s: String) -> String { s.replace("\ndtype: int64", "").replace("\ndtype: float64", "") }

/// `df.describe().iloc[1:, :]` as it is printed.
pub fn describe_table(cols: &[(String, Vec<f64>)]) -> String {
    let d: Vec<[f64; 8]> = cols.iter().map(|(_, v)| stats::describe(v)).collect();
    let f = Frame { index: stats::DESCRIBE_INDEX[1..].iter().map(|s| s.to_string()).collect(), columns: cols.iter().zip(&d).map(|((n, _), x)| (n.clone(), Col::Float(x[1..].to_vec()))).collect() };
    frame_repr(&f, &summary_options())
}
/// `df.corr()` as it is printed.
pub fn corr_table(cols: &[(String, Vec<f64>)]) -> String {
    let k = cols.len();
    let data: Vec<Vec<f64>> = cols.iter().map(|c| c.1.clone()).collect();
    let c = stats::corr(&data);
    let f = Frame { index: cols.iter().map(|c| c.0.clone()).collect(), columns: (0..k).map(|j| (cols[j].0.clone(), Col::Float((0..k).map(|i| c[i * k + j]).collect()))).collect() };
    frame_repr(&f, &summary_options())
}
/// `_remove_dtype(x.sum(axis=0))` of the annotation matrix (a frame made from a C-ordered array).
pub fn column_sums(cols: &[(String, Vec<f64>)], int: bool) -> String {
    let index: Vec<String> = cols.iter().map(|c| c.0.clone()).collect();
    let values = if int { Col::Int(cols.iter().map(|c| c.1.iter().map(|&v| v as i64).sum()).collect()) } else { Col::Float(stats::frame_sum_axis0(&cols.iter().map(|c| c.1.clone()).collect::<Vec<_>>(), Layout::Rows)) };
    remove_dtype(series_repr(&index, &values, None, &summary_options()))
}
/// `_remove_dtype(x.sum(axis=1).describe())`.
pub fn row_sums_describe(cols: &[(String, Vec<f64>)], int: bool) -> String {
    let data: Vec<Vec<f64>> = cols.iter().map(|c| c.1.clone()).collect();
    let d = if int {
        let n = data.first().map(|c| c.len()).unwrap_or(0);
        let sums: Vec<i64> = (0..n).map(|i| data.iter().map(|c| c[i] as i64).sum()).collect();
        stats::describe_int(&sums)
    } else { stats::describe(&stats::frame_sum_axis1(&data, Layout::Rows)) };
    let index: Vec<String> = stats::DESCRIBE_INDEX.iter().map(|s| s.to_string()).collect();
    remove_dtype(series_repr(&index, &Col::Float(d.to_vec()), None, &summary_options()))
}

/// A column of the summary table: floats, or 'NA' where there is no value.
fn column(v: Vec<Option<Cell>>) -> Col {
    let cells: Vec<Cell> = v.into_iter().map(|c| c.unwrap_or(Cell::Str("NA".into()))).collect();
    if cells.iter().all(|c| matches!(c, Cell::Float(_))) { Col::Float(cells.iter().map(|c| if let Cell::Float(x) = c { *x } else { 0.0 }).collect()) }
    else if cells.iter().all(|c| matches!(c, Cell::Int(_))) { Col::Int(cells.iter().map(|c| if let Cell::Int(x) = c { *x } else { 0 }).collect()) }
    else if cells.iter().all(|c| matches!(c, Cell::Str(_))) { Col::Str(cells.iter().map(|c| if let Cell::Str(x) = c { x.clone() } else { String::new() }).collect()) }
    else { Col::Obj(cells) }
}

/// A p-value of the summary table in the default mode: four decimals, or four significant
/// decimals in scientific notation below 0.0001; below the smallest double from its Z.
pub fn small_p(z: f64, p: f64) -> String {
    if p.is_nan() { return "NaN".into(); }
    if !(p < 1e-4) { return format!("{p:.4}"); }
    if p > 0.0 { let t = format!("{p:.4e}"); let (m, e) = t.split_once('e').unwrap(); return format!("{m}e-{:02}", -e.parse::<i64>().unwrap()); }
    let l = crate::munge::ln_2q(z.abs()) / std::f64::consts::LN_10;
    let mut e = l.floor();
    let mut m = format!("{:.4}", 10f64.powf(l - e));
    if m.starts_with("10") { e += 1.0; m = "1.0000".into(); }
    let e = e as i64;
    format!("{m}e-{:02}", -e)
}
/// `_get_rg_table(rg_paths, RG, args)`.
pub fn rg_table(paths: &[String], rg: &[Option<Rg>], prev: Option<(&[Option<f64>], &[Option<f64>])>) -> PyResult<String> {
    let n = paths.len() - 1;
    let fl = |x: f64| Some(Cell::Float(x));
    let get = |f: &dyn Fn(&Rg) -> Option<Cell>| -> Vec<Option<Cell>> { (0..n).map(|i| rg.get(i).and_then(|r| r.as_ref()).and_then(f)).collect() };
    let icpt = |r: &crate::regress::LdReg| if r.intercept_int { Some(Cell::Int(r.intercept as i64)) } else { fl(r.intercept) };
    let mut cols: Vec<(String, Col)> = vec![
        ("p1".into(), Col::Str(vec![paths[0].clone(); n])),
        ("p2".into(), Col::Str(paths[1..].to_vec())),
        ("rg".into(), column(get(&|r| r.rg.and_then(|x| fl(x.0))))),
        ("se".into(), column(get(&|r| r.rg.and_then(|x| fl(x.1))))),
        ("z".into(), column(get(&|r| r.rg.and_then(|x| fl(x.2))))),
        ("p".into(), column(get(&|r| r.rg.and_then(|x| fl(x.3))))),
    ];
    // correction (default mode): the table has four decimals, so a p-value below 0.0001 is printed
    // as 0.0000 by the original; here such a column is printed with every value in full
    if !crate::exact() {
        let ps: Vec<Option<(f64, f64)>> = (0..n).map(|i| rg.get(i).and_then(|r| r.as_ref()).and_then(|r| r.rg).map(|x| (x.2, x.3))).collect();
        if ps.iter().flatten().any(|&(_, p)| p < 1e-4) {
            cols[5].1 = Col::Str(ps.iter().map(|x| match x { None => "NA".to_string(), Some((z, p)) => small_p(*z, *p) }).collect());
        }
    }
    match prev {
        Some((p, k)) => {
            let mut c = Vec::new();
            for i in 0..n { c.push(h2_obs_to_liab(1.0, p[i + 1].unwrap(), k[i + 1].unwrap())?); }
            cols.push(("h2_liab".into(), column((0..n).map(|i| rg.get(i).and_then(|r| r.as_ref()).and_then(|r| fl(c[i] * r.hsq2.tot))).collect())));
            cols.push(("h2_liab_se".into(), column((0..n).map(|i| rg.get(i).and_then(|r| r.as_ref()).and_then(|r| fl(c[i] * r.hsq2.tot_se))).collect())));
        }
        None => {
            cols.push(("h2_obs".into(), column(get(&|r| fl(r.hsq2.tot)))));
            cols.push(("h2_obs_se".into(), column(get(&|r| fl(r.hsq2.tot_se)))));
        }
    }
    cols.push(("h2_int".into(), column(get(&|r| icpt(&r.hsq2)))));
    cols.push(("h2_int_se".into(), column(get(&|r| r.hsq2.intercept_se.and_then(fl)))));
    cols.push(("gcov_int".into(), column(get(&|r| icpt(&r.gencov)))));
    cols.push(("gcov_int_se".into(), column(get(&|r| r.gencov.intercept_se.and_then(fl)))));
    let f = Frame { index: (0..n).map(|i| i.to_string()).collect(), columns: cols };
    Ok(format!("{}\n", frame_to_string(&f, false, &Options::ldsc())))
}
