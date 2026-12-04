// SPDX-License-Identifier: GPL-3.0-or-later
// Part of ldsc_fast (https://github.com/fast-genetics/ldsc_fast). See LICENSE and THIRD_PARTY.md.
//! `ldscore/regressions.py` of the original: LD score regression for heritability (`Hsq`),
//! genetic covariance (`Gencov`) and genetic correlation (`RG`), operation for operation.
use crate::jackknife::{irwls, jknife, lstsq_jackknife_fast, ratio_jackknife, to_pseudovalues, weight, Jknife, Mat};
use crate::PyResult;
use fast_numpy::reduce::{mean, pairwise_sum};
use fast_numpy::stats::median;
use fast_numpy::text::array2string_2d;

/// `s(x)` of the original: `str(numpy.matrix(x))` at precision 4 without its brackets.
pub fn s(rows: &[Vec<f64>]) -> String { array2string_2d(rows, 4, 1000).replace(['[', ']'], "").trim().to_string() }
pub fn s1(x: f64) -> String { s(&[vec![x]]) }

/// `chi2.sf(Z**2, 1)` and Z; a division by zero gives Z = inf, as the original catches it.
pub fn p_z_norm(est: f64, se: f64) -> (f64, f64) {
    let z = if se == 0.0 { f64::INFINITY } else { est / se };
    (fast_scipy::chi2_sf(z * z, 1.0), z)
}

/// `h2_obs_to_liab(h2_obs, P, K)`.
pub fn h2_obs_to_liab(h2_obs: f64, p: f64, k: f64) -> PyResult<f64> {
    if p.is_nan() && k.is_nan() { return Ok(h2_obs); }
    if k <= 0.0 || k >= 1.0 { return Err("ValueError: K must be in the range (0,1)".into()); }
    if p <= 0.0 || p >= 1.0 { return Err("ValueError: P must be in the range (0,1)".into()); }
    let thresh = fast_scipy::norm_isf(k);
    let pdf = fast_scipy::norm_pdf(thresh);
    let conversion_factor = k * k * ((1.0 - k) * (1.0 - k)) / (p * (1.0 - p) * (pdf * pdf));
    Ok(h2_obs * conversion_factor)
}

/// `gencov_obs_to_liab(gencov_obs, P1, P2, K1, K2)`.
pub fn gencov_obs_to_liab(gencov_obs: f64, p1: Option<f64>, p2: Option<f64>, k1: Option<f64>, k2: Option<f64>) -> PyResult<f64> {
    let (mut c1, mut c2) = (1.0, 1.0);
    if let (Some(p), Some(k)) = (p1, k1) { c1 = h2_obs_to_liab(1.0, p, k)?.sqrt(); }
    if let (Some(p), Some(k)) = (p2, k2) { c2 = h2_obs_to_liab(1.0, p, k)?.sqrt(); }
    Ok(gencov_obs * c1 * c2)
}

/// The weights of a regression, given the current estimates (the second argument is the
/// intercept from the coefficients, or None when it is fixed).
#[derive(Clone)]
pub enum Kind {
    Hsq,
    /// N1, N2 of every SNP, the two heritabilities and their intercepts
    Gencov { n1: Vec<f64>, n2: Vec<f64>, hsq1: f64, hsq2: f64, int1: f64, int2: f64 },
}

fn hsq_weights(ld: &[f64], w_ld: &[f64], n: &[f64], m: f64, hsq: f64, intercept: Option<f64>) -> Vec<f64> {
    let intercept = intercept.unwrap_or(1.0);
    // Python's max(hsq, 0.0) and min(hsq, 1.0): a NaN stays
    let hsq = if 0.0 > hsq { 0.0 } else { hsq };
    let hsq = if 1.0 < hsq { 1.0 } else { hsq };
    (0..ld.len()).map(|i| {
        let (l, wl) = (ld[i].max(1.0), w_ld[i].max(1.0));
        let c = hsq * n[i] / m;
        let v = intercept + c * l;
        let het_w = 1.0 / (2.0 * (v * v));
        het_w * (1.0 / wl)
    }).collect()
}

#[allow(clippy::too_many_arguments)]
fn gencov_weights(ld: &[f64], w_ld: &[f64], n1: &[f64], n2: &[f64], m: f64, h1: f64, h2: f64, rho_g: f64, int_gencov: Option<f64>, int1: f64, int2: f64) -> Vec<f64> {
    let int_gencov = int_gencov.unwrap_or(0.0);
    let clip = |h: f64| { let h = if 0.0 > h { 0.0 } else { h }; if 1.0 < h { 1.0 } else { h } };
    let (h1, h2) = (clip(h1), clip(h2));
    let rho_g = if 1.0 < rho_g { 1.0 } else { rho_g };
    let rho_g = if -1.0 > rho_g { -1.0 } else { rho_g };
    (0..ld.len()).map(|i| {
        let (l, wl) = (ld[i].max(1.0), w_ld[i].max(1.0));
        let a = n1[i] * (h1 * l) / m + int1;
        let b = n2[i] * (h2 * l) / m + int2;
        let sqrt_n1n2 = (n1[i] * n2[i]).sqrt();
        let c = sqrt_n1n2 * (rho_g * l) / m + int_gencov;
        let het_w = 1.0 / (a * b + c * c);
        het_w * (1.0 / wl)
    }).collect()
}

/// Everything `LD_Score_Regression.__init__` leaves on the object.
#[derive(Clone, Default)]
pub struct LdReg {
    pub n_annot: usize,
    pub constrain_intercept: bool,
    pub intercept: f64,
    pub intercept_se: Option<f64>,
    /// the fixed intercept is a Python int (`--no-intercept`), printed without a decimal point
    pub intercept_int: bool,
    pub n_blocks: usize,
    pub twostep_filtered: Option<usize>,
    pub coef: Vec<f64>, pub coef_cov: Mat, pub coef_se: Vec<f64>,
    pub cat: Vec<f64>, pub cat_cov: Mat, pub cat_se: Vec<f64>,
    pub tot: f64, pub tot_cov: f64, pub tot_se: f64,
    pub prop: Vec<f64>, pub prop_cov: Mat, pub prop_se: Vec<f64>,
    pub enrichment: Vec<f64>, pub m_prop: Vec<f64>,
    pub tot_delete_values: Vec<f64>,
    pub part_delete_values: Mat,
    pub m: Vec<f64>,
    // Hsq
    pub mean_chisq: f64, pub lambda_gc: f64,
    pub ratio: Option<(f64, f64)>,
    // Gencov
    pub p: f64, pub z: f64, pub mean_z1z2: f64,
}

/// `LD_Score_Regression.__init__(y, x, w, N, M, n_blocks, intercept, step1_ii, old_weights)`.
/// `x`: one row per SNP, one column per annotation (the original holds it column after
/// column, which makes its row sums plain left-to-right sums).
#[allow(clippy::too_many_arguments)]
pub fn ld_score_regression(kind: &Kind, y: &[f64], x: &Mat, w: &[f64], n: &[f64], m: &[f64], n_blocks: usize, intercept: Option<f64>, step1_ii: Option<&[bool]>, old_weights: bool) -> PyResult<LdReg> {
    let (n_snp, n_annot) = (x.r, x.c);
    let null_intercept = match kind { Kind::Hsq => 1.0, Kind::Gencov { .. } => 0.0 };
    let m_tot = pairwise_sum(m);
    let x_tot: Vec<f64> = (0..n_snp).map(|i| { let mut t = x.at(i, 0); for j in 1..n_annot { t += x.at(i, j); } t }).collect();
    let constrain_intercept = intercept.is_some();
    // aggregate(y, x_tot, N, M_tot, intercept)
    let tot_agg = {
        let num = m_tot * (mean(y) - intercept.unwrap_or(null_intercept));
        let xn: Vec<f64> = x_tot.iter().zip(n).map(|(a, b)| a * b).collect();
        num / mean(&xn)
    };
    let weights_of = |ld: &[f64], w_ld: &[f64], nn: &[f64], sub: Option<&[usize]>, est: f64, icpt: Option<f64>, m_arg: f64| -> Vec<f64> {
        match kind {
            Kind::Hsq => hsq_weights(ld, w_ld, nn, m_arg, est, icpt),
            Kind::Gencov { n1, n2, hsq1, hsq2, int1, int2 } => {
                let (a, b): (Vec<f64>, Vec<f64>) = match sub { Some(k) => (k.iter().map(|&i| n1[i]).collect(), k.iter().map(|&i| n2[i]).collect()), None => (n1.clone(), n2.clone()) };
                gencov_weights(ld, w_ld, &a, &b, m_arg, *hsq1, *hsq2, est, icpt, *int1, *int2)
            }
        }
    };
    // _update_weights(x_tot, w, N, M_tot, tot_agg, intercept): Hsq takes the null intercept when none is given, Gencov passes None on
    let initial_w = match kind { Kind::Hsq => weights_of(&x_tot, w, n, None, tot_agg, Some(intercept.unwrap_or(1.0)), m_tot), Kind::Gencov { .. } => weights_of(&x_tot, w, n, None, tot_agg, intercept, m_tot) };
    let nbar = mean(n);
    let mut xs = Mat::new(n_snp, n_annot, (0..n_snp * n_annot).map(|k| n[k / n_annot] * x.d[k] / nbar).collect());
    let mut x_tot_m = Mat::new(n_snp, 1, x_tot.clone());
    let append = |a: &Mat| -> Mat { let mut d = Vec::with_capacity(a.r * (a.c + 1)); for i in 0..a.r { d.extend_from_slice(&a.d[i * a.c..(i + 1) * a.c]); d.push(1.0); } Mat::new(a.r, a.c + 1, d) };
    let mut yp: Vec<f64>;
    if !constrain_intercept { xs = append(&xs); x_tot_m = append(&x_tot_m); yp = y.to_vec(); } else { let c = intercept.unwrap(); yp = y.iter().map(|v| v - c).collect(); }
    // _update_func(coef, ref_ld_tot, w_ld, N, M, Nbar, intercept, ii)
    let update = |coef: &[f64], ref_ld_tot: &Mat, w_ld: &[f64], nn: &[f64], icpt: Option<f64>, sub: Option<&[usize]>| -> PyResult<Vec<f64>> {
        let est = m_tot * coef[0] / nbar;
        let icpt_used = match icpt {
            None => Some(coef[1]),
            Some(c) => { if matches!(kind, Kind::Hsq) && ref_ld_tot.c > 1 { return Err("ValueError: Design matrix has intercept column for constrained intercept regression!".into()); } Some(c) }
        };
        let ld = ref_ld_tot.col(0);
        Ok(weights_of(&ld, w_ld, nn, sub, est, icpt_used, m_tot))
    };
    let mut twostep_filtered = None;
    let jk: Jknife;
    if step1_ii.is_some() && constrain_intercept { return Err("ValueError: twostep is not compatible with constrain_intercept.".into()); }
    else if step1_ii.is_some() && n_annot > 1 { return Err("ValueError: twostep not compatible with partitioned LD Score yet.".into()); }
    else if let Some(ii) = step1_ii {
        let keep: Vec<usize> = (0..n_snp).filter(|&i| ii[i]).collect();
        let n1 = keep.len();
        twostep_filtered = Some(n_snp - n1);
        let x1 = xs.rows(&keep);
        let pick = |v: &[f64]| -> Vec<f64> { keep.iter().map(|&i| v[i]).collect() };
        let (yp1, w1, nn1, initial_w1) = (pick(&yp), pick(w), pick(n), pick(&initial_w));
        let step1 = irwls(&x1, &yp1, &|c| update(c, &x1, &w1, &nn1, None, Some(&keep)), n_blocks, &initial_w1, None)?;
        let step1_int = step1.est.d[n_annot];
        for v in yp.iter_mut() { *v -= step1_int; }
        let x2 = xs.cols(0, xs.c - 1);
        let x_tot2 = x_tot_m.cols(0, x_tot_m.c - 1);
        // update_separators(s, ii): the block boundaries of step 1 as positions among all SNPs
        let mut seps = vec![0usize];
        for &b in &step1.separators[1..step1.separators.len() - 1] { seps.push(keep[b]); }
        seps.push(n_snp);
        let step2 = irwls(&x2, &yp, &|c| update(c, &x_tot2, w, n, Some(step1_int), None), n_blocks, &initial_w, Some(seps))?;
        let c = {
            let a: Vec<f64> = (0..n_snp).map(|i| initial_w[i] * x2.d[i]).collect();
            let b: Vec<f64> = (0..n_snp).map(|i| initial_w[i] * (x2.d[i] * x2.d[i])).collect();
            pairwise_sum(&a) / pairwise_sum(&b)
        };
        // _combine_twostep_jknives
        let nb = step1.delete_values.r;
        let est = Mat::new(1, 2, vec![step2.est.d[0], step1_int]);
        let mut dv = Mat::zeros(nb, 2);
        for i in 0..nb {
            dv.d[i * 2 + 1] = step1.delete_values.at(i, 1);
            dv.d[i * 2] = step2.delete_values.at(i, 0) - c * (step1.delete_values.at(i, 1) - step1_int);
        }
        let pseudo = to_pseudovalues(&dv, &est);
        let (jknife_est, jknife_var, jknife_se, jknife_cov) = jknife(&pseudo);
        jk = Jknife { est, jknife_est, jknife_var, jknife_se, jknife_cov, delete_values: dv, separators: Vec::new() };
    } else if old_weights {
        let iw: Vec<f64> = initial_w.iter().map(|v| v.sqrt()).collect();
        let xw = weight(&xs, &iw)?;
        let yw = weight(&Mat::new(n_snp, 1, yp.clone()), &iw)?;
        jk = lstsq_jackknife_fast(&xw, &yw.d, Some(n_blocks), None)?;
    } else {
        jk = irwls(&xs, &yp, &|c| update(c, &x_tot_m, w, n, intercept, None), n_blocks, &initial_w, None)?;
    }
    let p = n_annot;
    let nb = jk.delete_values.r;
    let coef: Vec<f64> = (0..p).map(|j| jk.est.d[j] / nbar).collect();
    let nbar2 = nbar * nbar;
    let coef_cov = Mat::new(p, p, (0..p * p).map(|k| jk.jknife_cov.at(k / p, k % p) / nbar2).collect());
    let coef_se: Vec<f64> = (0..p).map(|j| coef_cov.at(j, j).sqrt()).collect();
    let cat: Vec<f64> = (0..p).map(|j| m[j] * coef[j]).collect();
    let cat_cov = Mat::new(p, p, (0..p * p).map(|k| (m[k / p] * m[k % p]) * coef_cov.d[k]).collect());
    let cat_se: Vec<f64> = (0..p).map(|j| cat_cov.at(j, j).sqrt()).collect();
    let tot = pairwise_sum(&cat);
    let tot_cov = pairwise_sum(&cat_cov.d);
    let tot_se = tot_cov.sqrt();
    // _prop
    let numer = Mat::new(nb, p, (0..nb * p).map(|k| m[k % p] * jk.delete_values.at(k / p, k % p) / nbar).collect());
    let denom_row: Vec<f64> = (0..nb).map(|i| pairwise_sum(&numer.d[i * p..(i + 1) * p])).collect();
    let denom = Mat::new(nb, p, (0..nb * p).map(|k| 0.0 + denom_row[k / p] * 1.0).collect());
    let prop_j = ratio_jackknife(&Mat::new(1, p, cat.iter().map(|c| c / tot).collect()), &numer, &denom);
    let m_prop: Vec<f64> = m.iter().map(|v| v / m_tot).collect();
    let enrichment: Vec<f64> = (0..p).map(|j| (cat[j] / m[j]) / (tot / m_tot)).collect();
    let (icpt, icpt_se) = if !constrain_intercept { (jk.est.d[p], Some(jk.jknife_se.d[p])) } else { (intercept.unwrap(), None) };
    let tot_delete_values: Vec<f64> = (0..nb).map(|i| { let mut t = 0.0f64; for j in 0..p { t += jk.delete_values.at(i, j) * m[j]; } t / nbar }).collect();
    let part_delete_values = Mat::new(nb, p, (0..nb * p).map(|k| jk.delete_values.at(k / p, k % p) / nbar).collect());
    Ok(LdReg { n_annot, constrain_intercept, intercept: icpt, intercept_se: icpt_se, n_blocks, twostep_filtered, coef, coef_cov, coef_se, cat, cat_cov, cat_se, tot, tot_cov, tot_se,
        prop: prop_j.est.d.clone(), prop_cov: prop_j.jknife_cov, prop_se: prop_j.jknife_se.d, enrichment, m_prop, tot_delete_values, part_delete_values, m: m.to_vec(), ..Default::default() })
}

/// `Hsq(y, x, w, N, M, n_blocks, intercept, twostep, old_weights)`; `y` is chi-square.
#[allow(clippy::too_many_arguments)]
pub fn hsq(y: &[f64], x: &Mat, w: &[f64], n: &[f64], m: &[f64], n_blocks: usize, intercept: Option<f64>, twostep: Option<f64>, old_weights: bool) -> PyResult<LdReg> {
    let ii: Option<Vec<bool>> = twostep.map(|t| y.iter().map(|&v| v < t).collect());
    let mut r = ld_score_regression(&Kind::Hsq, y, x, w, n, m, n_blocks, intercept, ii.as_deref(), old_weights)?;
    r.mean_chisq = mean(y);
    r.lambda_gc = median(y) / 0.4549;
    if !r.constrain_intercept && r.mean_chisq > 1.0 {
        let se = r.intercept_se.unwrap();
        r.ratio = Some(((r.intercept - 1.0) / (r.mean_chisq - 1.0), se / (r.mean_chisq - 1.0)));
    }
    Ok(r)
}

impl LdReg {
    /// `Hsq.summary(ref_ld_colnames, P, K, overlap)`.
    pub fn hsq_summary(&self, ref_ld_colnames: &[String], pk: Option<(f64, f64)>, overlap: bool) -> PyResult<String> {
        let (t, c) = match pk { Some((p, k)) => ("Liability", h2_obs_to_liab(1.0, p, k)?), None => ("Observed", 1.0) };
        let row = |v: &[f64]| s(&[v.iter().map(|x| c * x).collect()]);
        let mut out = vec![format!("Total {t} scale h2: {} ({})", s1(c * self.tot), s1(c * self.tot_se))];
        if self.n_annot > 1 {
            out.push(format!("Categories: {}", ref_ld_colnames.join(" ")));
            if !overlap {
                out.push(format!("{t} scale h2: {}", row(&self.cat)));
                out.push(format!("{t} scale h2 SE: {}", row(&self.cat_se)));
                out.push(format!("Proportion of SNPs: {}", s(&[self.m_prop.clone()])));
                out.push(format!("Proportion of h2g: {}", s(&[self.prop.clone()])));
                out.push(format!("Enrichment: {}", s(&[self.enrichment.clone()])));
                out.push(format!("Coefficients: {}", s(&[self.coef.clone()])));
                out.push(format!("Coefficient SE: {}", s(&[self.coef_se.clone()])));
            }
        }
        out.push(format!("Lambda GC: {}", s1(self.lambda_gc)));
        out.push(format!("Mean Chi^2: {}", s1(self.mean_chisq)));
        if self.constrain_intercept {
            out.push(format!("Intercept: constrained to {}", if self.intercept_int { (self.intercept as i64).to_string() } else { s1(self.intercept) }));
        } else {
            out.push(format!("Intercept: {} ({})", s1(self.intercept), s1(self.intercept_se.unwrap())));
            if self.mean_chisq > 1.0 {
                let (ratio, ratio_se) = self.ratio.unwrap();
                if ratio < 0.0 { out.push("Ratio < 0 (usually indicates GC correction).".into()); } else { out.push(format!("Ratio: {} ({})", s1(ratio), s1(ratio_se))); }
            } else {
                out.push("Ratio: NA (mean chi^2 < 1)".into());
            }
        }
        Ok(out.join("\n").replace(['[', ']'], "").trim().to_string())
    }

    /// `Gencov.summary(ref_ld_colnames, P, K)`.
    pub fn gencov_summary(&self, ref_ld_colnames: &[String], p: [Option<f64>; 2], k: [Option<f64>; 2]) -> PyResult<String> {
        let liab = p.iter().all(|v| v.is_some()) && k.iter().all(|v| v.is_some());
        let (t, c) = if liab { ("Liability", gencov_obs_to_liab(1.0, p[0], p[1], k[0], k[1])?) } else { ("Observed", 1.0) };
        let row = |v: &[f64]| s(&[v.iter().map(|x| c * x).collect()]);
        let mut out = vec![format!("Total {t} scale gencov: {} ({})", s1(c * self.tot), s1(c * self.tot_se))];
        if self.n_annot > 1 {
            out.push(format!("Categories: {}", ref_ld_colnames.join(" ")));
            out.push(format!("{t} scale gencov: {}", row(&self.cat)));
            out.push(format!("{t} scale gencov SE: {}", row(&self.cat_se)));
            out.push(format!("Proportion of SNPs: {}", s(&[self.m_prop.clone()])));
            out.push(format!("Proportion of gencov: {}", s(&[self.prop.clone()])));
            out.push(format!("Enrichment: {}", s(&[self.enrichment.clone()])));
        }
        out.push(format!("Mean z1*z2: {}", s1(self.mean_z1z2)));
        if self.constrain_intercept { out.push(format!("Intercept: constrained to {}", if self.intercept_int { (self.intercept as i64).to_string() } else { s1(self.intercept) })); }
        else { out.push(format!("Intercept: {} ({})", s1(self.intercept), s1(self.intercept_se.unwrap()))); }
        Ok(out.join("\n").replace(['[', ']'], "").trim().to_string())
    }
}

/// `Gencov(z1, z2, x, w, N1, N2, M, hsq1, hsq2, intercept_hsq1, intercept_hsq2, n_blocks, intercept_gencov, twostep)`.
#[allow(clippy::too_many_arguments)]
pub fn gencov(z1: &[f64], z2: &[f64], x: &Mat, w: &[f64], n1: &[f64], n2: &[f64], m: &[f64], hsq1: f64, hsq2: f64, int1: f64, int2: f64, n_blocks: usize, intercept_gencov: Option<f64>, twostep: Option<f64>) -> PyResult<LdReg> {
    let y: Vec<f64> = z1.iter().zip(z2).map(|(a, b)| a * b).collect();
    let ii: Option<Vec<bool>> = twostep.map(|t| z1.iter().zip(z2).map(|(a, b)| a * a < t && b * b < t).collect());
    let nn: Vec<f64> = n1.iter().zip(n2).map(|(a, b)| (a * b).sqrt()).collect();
    let kind = Kind::Gencov { n1: n1.to_vec(), n2: n2.to_vec(), hsq1, hsq2, int1, int2 };
    let mut r = ld_score_regression(&kind, &y, x, w, &nn, m, n_blocks, intercept_gencov, ii.as_deref(), false)?;
    let (p, z) = p_z_norm(r.tot, r.tot_se);
    r.p = p; r.z = z;
    r.mean_z1z2 = mean(&y);
    Ok(r)
}

/// `RG(...)`: the two heritabilities, the genetic covariance and their ratio.
pub struct Rg {
    pub hsq1: LdReg, pub hsq2: LdReg, pub gencov: LdReg,
    pub intercept_gencov: Option<f64>,
    pub negative_hsq: bool,
    /// rg_ratio, rg_se, z, p when the heritabilities are positive
    pub rg: Option<(f64, f64, f64, f64)>,
}

#[allow(clippy::too_many_arguments)]
pub fn rg(z1: &[f64], z2: &[f64], x: &Mat, w: &[f64], n1: &[f64], n2: &[f64], m: &[f64], intercept_hsq1: Option<f64>, intercept_hsq2: Option<f64>, intercept_gencov: Option<f64>, n_blocks: usize, twostep: Option<f64>) -> PyResult<Rg> {
    let sq = |z: &[f64]| -> Vec<f64> { z.iter().map(|v| v * v).collect() };
    let h1 = hsq(&sq(z1), x, w, n1, m, n_blocks, intercept_hsq1, twostep, false)?;
    let h2 = hsq(&sq(z2), x, w, n2, m, n_blocks, intercept_hsq2, twostep, false)?;
    let g = gencov(z1, z2, x, w, n1, n2, m, h1.tot, h2.tot, h1.intercept, h2.intercept, n_blocks, intercept_gencov, twostep)?;
    if h1.tot <= 0.0 || h2.tot <= 0.0 { return Ok(Rg { hsq1: h1, hsq2: h2, gencov: g, intercept_gencov, negative_hsq: true, rg: None }); }
    let rg_ratio = g.tot / (h1.tot * h2.tot).sqrt();
    let nb = g.tot_delete_values.len();
    let denom = Mat::new(nb, 1, (0..nb).map(|i| (h1.tot_delete_values[i] * h2.tot_delete_values[i]).sqrt()).collect());
    let numer = Mat::new(nb, 1, g.tot_delete_values.clone());
    let j = ratio_jackknife(&Mat::new(1, 1, vec![rg_ratio]), &numer, &denom);
    let rg_se = j.jknife_se.d[0];
    let (p, z) = p_z_norm(rg_ratio, rg_se);
    Ok(Rg { hsq1: h1, hsq2: h2, gencov: g, intercept_gencov, negative_hsq: false, rg: Some((rg_ratio, rg_se, z, p)) })
}

impl Rg {
    /// `RG.summary()`.
    pub fn summary(&self) -> String {
        let mut out: Vec<String> = Vec::new();
        match self.rg {
            None => {
                out.push("Genetic Correlation: nan (nan) (h2  out of bounds) ".into());
                out.push("Z-score: nan (nan) (h2  out of bounds)".into());
                out.push("P: nan (nan) (h2  out of bounds)".into());
                out.push("WARNING: One of the h2's was out of bounds.".into());
                out.push("This usually indicates a data-munging error or that h2 or N is low.".into());
            }
            Some((r, _, _, _)) if r > 1.2 || r < -1.2 => {
                out.push("Genetic Correlation: nan (nan) (rg out of bounds) ".into());
                out.push("Z-score: nan (nan) (rg out of bounds)".into());
                out.push("P: nan (nan) (rg out of bounds)".into());
                out.push("WARNING: rg was out of bounds.".into());
                if self.intercept_gencov.is_none() { out.push("This often means that h2 is not significantly different from zero.".into()); }
                else { out.push("This often means that you have constrained the intercepts to the wrong values.".into()); }
            }
            Some((r, se, z, p)) => {
                out.push(format!("Genetic Correlation: {} ({})", s1(r), s1(se)));
                out.push(format!("Z-score: {}", s1(z)));
                out.push(format!("P: {}", if p == 0.0 && !crate::exact() { crate::show::small_p(z, p) } else { s1(p) }));
            }
        }
        out.join("\n").replace(['[', ']'], "").trim().to_string()
    }
}
