// SPDX-License-Identifier: GPL-3.0-or-later
// Part of ldsc_fast (https://github.com/fast-genetics/ldsc_fast). See LICENSE and THIRD_PARTY.md.
//! `ldscore/jackknife.py` and `ldscore/irwls.py` of the original: the block jackknife on the
//! normal equations, the ratio jackknife, and the two rounds of re-weighting.
use crate::PyResult;
use fast_numpy::linalg;
use fast_numpy::reduce::{pairwise_sum, sum_rows};
use fast_numpy::stats::{cov_of_rows, linspace};

/// A matrix, row after row.
#[derive(Clone, Debug, Default)]
pub struct Mat { pub r: usize, pub c: usize, pub d: Vec<f64> }
impl Mat {
    pub fn new(r: usize, c: usize, d: Vec<f64>) -> Mat { assert_eq!(d.len(), r * c); Mat { r, c, d } }
    pub fn zeros(r: usize, c: usize) -> Mat { Mat { r, c, d: vec![0.0; r * c] } }
    pub fn at(&self, i: usize, j: usize) -> f64 { self.d[i * self.c + j] }
    pub fn col(&self, j: usize) -> Vec<f64> { (0..self.r).map(|i| self.at(i, j)).collect() }
    pub fn rows(&self, keep: &[usize]) -> Mat { let mut d = Vec::with_capacity(keep.len() * self.c); for &i in keep { d.extend_from_slice(&self.d[i * self.c..(i + 1) * self.c]); } Mat::new(keep.len(), self.c, d) }
    pub fn cols(&self, lo: usize, hi: usize) -> Mat { let mut d = Vec::with_capacity(self.r * (hi - lo)); for i in 0..self.r { d.extend_from_slice(&self.d[i * self.c + lo..i * self.c + hi]); } Mat::new(self.r, hi - lo, d) }
    pub fn map(&self, f: impl Fn(f64) -> f64) -> Mat { Mat::new(self.r, self.c, self.d.iter().map(|&v| f(v)).collect()) }
}

pub fn linalg_err(e: linalg::LinAlgError) -> String { format!("numpy.linalg.LinAlgError: {e}") }

/// What every jackknife of the original holds.
#[derive(Clone, Debug, Default)]
pub struct Jknife {
    pub est: Mat,             // 1 x p
    pub jknife_est: Mat,
    pub jknife_var: Mat,
    pub jknife_se: Mat,
    pub jknife_cov: Mat,      // p x p
    pub delete_values: Mat,   // n_blocks x p
    pub separators: Vec<usize>,
}

/// `Jackknife.get_separators(N, n_blocks)`: floor(linspace(0, N, n_blocks + 1)).
pub fn get_separators(n: usize, n_blocks: usize) -> Vec<usize> { linspace(0.0, n as f64, n_blocks + 1).iter().map(|v| v.floor() as usize).collect() }

/// `Jackknife.jknife(pseudovalues)`: estimate, variance, standard error and covariance.
pub fn jknife(pseudo: &Mat) -> (Mat, Mat, Mat, Mat) {
    let (nb, p) = (pseudo.r, pseudo.c);
    let cov = Mat::new(p, p, cov_of_rows(&pseudo.d, nb, p).iter().map(|v| v / nb as f64).collect());
    let var = Mat::new(1, p, (0..p).map(|j| cov.at(j, j)).collect());
    let se = var.map(|v| v.sqrt());
    let est = Mat::new(1, p, sum_rows(&pseudo.d, nb, p).iter().map(|s| s / nb as f64).collect());
    (est, var, se, cov)
}

/// `Jackknife.delete_values_to_pseudovalues(delete_values, est)`.
pub fn to_pseudovalues(delete_values: &Mat, est: &Mat) -> Mat {
    let (nb, p) = (delete_values.r, delete_values.c);
    let mut d = vec![0.0; nb * p];
    for i in 0..nb { for j in 0..p { d[i * p + j] = nb as f64 * est.d[j] - (nb as f64 - 1.0) * delete_values.at(i, j); } }
    Mat::new(nb, p, d)
}

/// `LstsqJackknifeFast(x, y, n_blocks, separators)`.
pub fn lstsq_jackknife_fast(x: &Mat, y: &[f64], n_blocks: Option<usize>, separators: Option<Vec<usize>>) -> PyResult<Jknife> {
    let (n, p) = (x.r, x.c);
    if p > n { return Err("ValueError: More dimensions than datapoints.".into()); }
    let s: Vec<usize> = match separators {
        Some(mut s) => {
            if s.iter().copied().max() != Some(n) { return Err("ValueError: Max(separators) must be equal to number of data points.".into()); }
            if s.iter().copied().min() != Some(0) { return Err("ValueError: Max(separators) must be equal to 0.".into()); }
            s.sort();
            s
        }
        None => get_separators(n, n_blocks.ok_or("ValueError: Must specify either n_blocks or separators.")?),
    };
    let nb = s.len() - 1;
    if nb > n { return Err("ValueError: More blocks than data points.".into()); }
    // the normal equations of every block: sums over its rows, in their order
    let mut xty = vec![0.0f64; nb * p];
    let mut xtx = vec![0.0f64; nb * p * p];
    for i in 0..nb {
        for a in 0..p {
            let mut t = 0.0f64;
            for l in s[i]..s[i + 1] { t += x.at(l, a) * y[l]; }
            xty[i * p + a] = t;
            for b in a..p {
                let mut t = 0.0f64;
                for l in s[i]..s[i + 1] { t += x.at(l, a) * x.at(l, b); }
                xtx[i * p * p + a * p + b] = t;
                xtx[i * p * p + b * p + a] = t;
            }
        }
    }
    let xty_tot = sum_rows(&xty, nb, p);
    let xtx_tot = sum_rows(&xtx, nb, p * p);
    let est = Mat::new(1, p, linalg::solve(&xtx_tot, p, &xty_tot).map_err(linalg_err)?);
    let mut dv = Mat::zeros(nb, p);
    for j in 0..nb {
        let dxty: Vec<f64> = (0..p).map(|a| xty_tot[a] - xty[j * p + a]).collect();
        let dxtx: Vec<f64> = (0..p * p).map(|a| xtx_tot[a] - xtx[j * p * p + a]).collect();
        let sol = linalg::solve(&dxtx, p, &dxty).map_err(linalg_err)?;
        dv.d[j * p..(j + 1) * p].copy_from_slice(&sol);
    }
    let pseudo = to_pseudovalues(&dv, &est);
    let (jknife_est, jknife_var, jknife_se, jknife_cov) = jknife(&pseudo);
    Ok(Jknife { est, jknife_est, jknife_var, jknife_se, jknife_cov, delete_values: dv, separators: s })
}

/// `RatioJackknife(est, numer_delete_values, denom_delete_values)`: returns the estimate
/// given, and the jackknife covariance and standard error.
pub fn ratio_jackknife(est: &Mat, numer: &Mat, denom: &Mat) -> Jknife {
    let (nb, p) = (numer.r, numer.c);
    let mut pseudo = Mat::zeros(nb, p);
    for j in 0..nb { for k in 0..p { pseudo.d[j * p + k] = nb as f64 * est.d[k] - (nb as f64 - 1.0) * numer.at(j, k) / denom.at(j, k); } }
    let (jknife_est, jknife_var, jknife_se, jknife_cov) = jknife(&pseudo);
    Jknife { est: est.clone(), jknife_est, jknife_var, jknife_se, jknife_cov, delete_values: Mat::default(), separators: Vec::new() }
}

/// `IRWLS._weight(x, w)`: every row times its weight, the weights divided by their sum.
pub fn weight(x: &Mat, w: &[f64]) -> PyResult<Mat> {
    if w.iter().any(|&v| v <= 0.0) { return Err("ValueError: Weights must be > 0".into()); }
    let total = pairwise_sum(w);
    let wn: Vec<f64> = w.iter().map(|v| v / total).collect();
    let mut d = Vec::with_capacity(x.d.len());
    for i in 0..x.r { for j in 0..x.c { d.push(x.at(i, j) * wn[i]); } }
    Ok(Mat::new(x.r, x.c, d))
}

/// `IRWLS(x, y, update_func, n_blocks, w, separators)`: two rounds of weighted least squares,
/// each giving new weights through `update` (which gets the coefficients), then the block
/// jackknife with the last weights.
pub fn irwls(x: &Mat, y: &[f64], update: &dyn Fn(&[f64]) -> PyResult<Vec<f64>>, n_blocks: usize, w: &[f64], separators: Option<Vec<usize>>) -> PyResult<Jknife> {
    let (n, p) = (x.r, x.c);
    if p > n { return Err("ValueError: More dimensions than datapoints.".into()); }
    // numpy raises on the square root of a negative weight (the original sets np.seterr(invalid='raise'))
    let root = |w: &[f64]| -> PyResult<Vec<f64>> { if w.iter().any(|v| *v < 0.0) { Err("FloatingPointError: invalid value encountered in sqrt".into()) } else { Ok(w.iter().map(|v| v.sqrt()).collect()) } };
    let mut w: Vec<f64> = root(w)?;
    let ym = Mat::new(n, 1, y.to_vec());
    for _ in 0..2 {
        let xw = weight(x, &w)?;
        let yw = weight(&ym, &w)?;
        let coef = linalg::lstsq(&xw.d, n, p, &yw.d).map_err(linalg_err)?;
        w = root(&update(&coef.x)?)?;
    }
    let xw = weight(x, &w)?;
    let yw = weight(&ym, &w)?;
    lstsq_jackknife_fast(&xw, &yw.d, Some(n_blocks), separators)
}
