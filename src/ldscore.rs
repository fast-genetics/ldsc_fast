// SPDX-License-Identifier: GPL-3.0-or-later
// Part of ldsc_fast (https://github.com/fast-genetics/ldsc_fast). See LICENSE and THIRD_PARTY.md.
//! LD scores: `ldscore/ldscore.py` of the original (PlinkBEDFile, getBlockLefts,
//! __corSumVarBlocks__), operation for operation. Every correlation is the sum over the
//! individuals, in their order, of the products of two standardised genotypes, as the
//! reference BLAS computes `numpy.dot`.
use fast_numpy::reduce::{pairwise_by, pairwise_sum};

/// `getBlockLefts(coords, max_dist)`: for each SNP the index of the leftmost SNP within the window.
pub fn get_block_lefts(coords: &[f64], max_dist: f64) -> Vec<usize> {
    let m = coords.len();
    let mut j = 0;
    let mut block_left = vec![0usize; m];
    for i in 0..m {
        while j < m && (coords[j] - coords[i]).abs() > max_dist { j += 1; }
        block_left[i] = j;
    }
    block_left
}

/// A PLINK .bed file in memory as the original holds it: two bits per call, the individuals
/// of a SNP padded to a multiple of four.
pub struct Bed {
    /// calls per SNP, one byte each: 0, 1, 2 copies as the original decodes them, 9 missing
    geno: Vec<u8>,
    pub m: usize,
    pub n: usize,
    pub kept_snps: Vec<usize>,
    pub freq: Vec<f64>,
    pub maf: Vec<f64>,
    current: usize,
    /// For the default mode: per SNP three bit sets over the individuals (at least one copy,
    /// two copies, called), then the mean and the divisor of its standardisation.
    planes: Vec<u64>,
    words: usize,
    avg: Vec<f64>,
    denom: Vec<f64>,
    complete: Vec<bool>,
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "popcnt")]
unsafe fn and_count_popcnt(a: &[u64], b: &[u64]) -> u32 { let mut c = 0u32; for (x, y) in a.iter().zip(b) { c += (x & y).count_ones(); } c }
fn and_count_plain(a: &[u64], b: &[u64]) -> u32 { let mut c = 0u32; for (x, y) in a.iter().zip(b) { c += (x & y).count_ones(); } c }
/// `row[j] += a[l] * b[l, j]` for every individual l in order: one multiplication and one
/// addition per element, never fused, so wider registers give the same bits.
#[inline(always)]
fn add_individuals_body(row: &mut [f64], ai: &[f64], bdiv: &[f64], nb: usize) {
    for (l, &x) in ai.iter().enumerate() {
        let bl = &bdiv[l * nb..(l + 1) * nb];
        for (rj, &bj) in row.iter_mut().zip(bl) { *rj += x * bj; }
    }
}
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn add_individuals_avx2(row: &mut [f64], ai: &[f64], bdiv: &[f64], nb: usize) { add_individuals_body(row, ai, bdiv, nb) }
#[inline]
fn add_individuals(row: &mut [f64], ai: &[f64], bdiv: &[f64], nb: usize, avx2: bool) {
    #[cfg(target_arch = "x86_64")]
    { if avx2 { return unsafe { add_individuals_avx2(row, ai, bdiv, nb) }; } }
    let _ = avx2;
    add_individuals_body(row, ai, bdiv, nb)
}
/// The number of individuals in both sets.
#[inline]
fn and_count(a: &[u64], b: &[u64], popcnt: bool) -> u32 {
    #[cfg(target_arch = "x86_64")]
    { if popcnt { return unsafe { and_count_popcnt(a, b) }; } }
    let _ = popcnt;
    and_count_plain(a, b)
}

/// What the original prints on standard output while it filters.
pub struct Filtered { pub messages: Vec<String> }

impl Bed {
    /// `PlinkBEDFile(fname, n, snp_list, keep_snps, keep_indivs, mafMin)`: `m` SNPs and `n`
    /// individuals in the file; `keep_indivs` and `keep_snps` are positions in the file.
    pub fn read(fname: &str, m: usize, n: usize, keep_snps: Option<&[usize]>, keep_indivs: Option<&[usize]>, maf_min: Option<f64>) -> Result<(Bed, Filtered), String> {
        if !fname.ends_with(".bed") { return Err("ValueError: .bed filename must end in .bed".into()); }
        let raw = std::fs::read(fname).map_err(|e| format!("FileNotFoundError: [Errno {}] {}: '{fname}'", e.raw_os_error().unwrap_or(2), crate::log::os_text(&e)))?;
        if raw.len() < 3 || raw[0] != 0x6C || raw[1] != 0x1B { return Err("OSError: Magic number from Plink .bed file not recognized".into()); }
        if raw[2] != 0x01 { return Err("OSError: Plink .bed file must be in default SNP-major mode".into()); }
        let nru = n + (4 - n % 4) % 4;
        let (real_len, exp_len) = ((raw.len() - 3) * 8, 2 * m * nru);
        if real_len != exp_len { return Err(format!("OSError: Plink .bed file has {real_len} bits, expected {exp_len}")); }
        let bytes_per = nru / 4;
        let mut messages = Vec::new();
        // the individuals that stay, in the order of keep_indivs
        let indivs: Vec<usize> = match keep_indivs {
            Some(k) => {
                if k.iter().any(|&i| i > n) { return Err("ValueError: keep_indivs indices out of bounds".into()); }
                if k.is_empty() { return Err("ValueError: After filtering, no individuals remain".into()); }
                messages.push(format!("After filtering, {} individuals remain", k.len()));
                k.to_vec()
            }
            None => (0..n).collect(),
        };
        let n_new = indivs.len();
        if let Some(k) = keep_snps { if k.iter().any(|&j| j > m) { return Err("ValueError: keep_snps indices out of bounds".into()); } }
        let all: Vec<usize>;
        let snps: &[usize] = match keep_snps { Some(k) => k, None => { all = (0..m).collect(); &all } };
        let maf_min = maf_min.unwrap_or(0.0);
        // bit pair (low, high) of the file -> the original's code: 00 -> 0, 01 (low 0, high 1) -> 1, 11 -> 2, 10 (low 1, high 0) -> 9
        const CODE: [u8; 4] = [0, 9, 1, 2];
        // the exact mode keeps one byte per call; the default mode keeps three bits and no bytes
        let counts = !crate::exact();
        let mut bed = Bed { geno: Vec::new(), m: 0, n: n_new, kept_snps: Vec::new(), freq: Vec::new(), maf: Vec::new(), current: 0, planes: Vec::new(), words: n_new.div_ceil(64), avg: Vec::new(), denom: Vec::new(), complete: Vec::new() };
        let mut x = vec![0.0f64; n_new];
        let (mut geno, mut kept, mut freq) = (Vec::with_capacity(if counts { 0 } else { snps.len() * n_new }), Vec::new(), Vec::new());
        let mut col = vec![0u8; n_new];
        for &j in snps {
            let row = &raw[3 + j * bytes_per..3 + (j + 1) * bytes_per];
            let (mut a, mut b, mut c) = (0usize, 0usize, 0usize);            // first bits set, second bits set, both
            for (e, &i) in indivs.iter().enumerate() {
                let two = (row[i / 4] >> (2 * (i % 4))) & 3;
                let (lo, hi) = ((two & 1) as usize, (two >> 1) as usize);
                a += lo; b += hi; c += lo & hi;
                col[e] = CODE[two as usize];
            }
            let major_ct = b + c;
            let n_nomiss = n_new + c - a;
            let f = if n_nomiss > 0 { major_ct as f64 / (2 * n_nomiss) as f64 } else { 0.0 };
            let het_miss_ct = a + b - 2 * c;
            if f.min(1.0 - f) > maf_min && het_miss_ct < n_new {
                freq.push(f);
                if counts { bed.push_planes(&col, &mut x); } else { geno.extend_from_slice(&col); }
                kept.push(j);
            }
        }
        let m_poly = kept.len();
        if m_poly == 0 { return Err("ValueError: After filtering, no SNPs remain".into()); }
        messages.push(format!("After filtering, {m_poly} SNPs remain"));
        let maf: Vec<f64> = freq.iter().map(|&f| f.min(1.0 - f)).collect();
        bed.geno = geno; bed.m = m_poly; bed.kept_snps = kept; bed.freq = freq; bed.maf = maf;
        Ok((bed, Filtered { messages }))
    }

    /// The mean of the called genotypes of SNP `j` and the divisor of its standardisation, as
    /// `nextSNPs` computes them (the standard deviation after the missing calls took the mean).
    fn mean_and_divisor(g: &[u8], x: &mut [f64]) -> (f64, f64) {
        let n = g.len();
        let present: Vec<f64> = g.iter().filter(|&&v| v != 9).map(|&v| v as f64).collect();
        let avg = pairwise_sum(&present) / present.len() as f64;
        for (xi, &v) in x.iter_mut().zip(g) { *xi = if v == 9 { avg } else { v as f64 }; }
        let mean = pairwise_sum(x) / n as f64;
        let var = pairwise_by(n, &|i| { let d = x[i] - mean; d * d }) / n as f64;
        let mut denom = var.sqrt();
        if denom == 0.0 { denom = 1.0; }
        (avg, denom)
    }

    /// Adds one SNP to the bit sets of the default mode.
    fn push_planes(&mut self, g: &[u8], x: &mut [f64]) {
        let w = self.words;
        let (avg, denom) = Bed::mean_and_divisor(g, x);
        self.avg.push(avg); self.denom.push(denom);
        let start = self.planes.len();
        self.planes.resize(start + 3 * w, 0);
        let p = &mut self.planes[start..];
        let mut all = true;
        for (l, &v) in g.iter().enumerate() {
            let bit = 1u64 << (l % 64);
            if v == 9 { all = false; continue; }
            p[2 * w + l / 64] |= bit;
            if v >= 1 { p[l / 64] |= bit; }
            if v == 2 { p[w + l / 64] |= bit; }
        }
        self.complete.push(all);
    }

    /// The correlation of the SNPs `i` and `j` from counts: the sum over the individuals of the
    /// products of the two standardised genotypes, divided by n, written out in the counts of
    /// the genotype pairs. The same quantity as the sum the exact mode takes, by another route.
    #[inline]
    fn corr_counts(&self, i: usize, j: usize, popcnt: bool) -> f64 {
        let w = self.words;
        let (pi, pj) = (&self.planes[i * 3 * w..(i + 1) * 3 * w], &self.planes[j * 3 * w..(j + 1) * 3 * w]);
        let (oi, ti, ci) = (&pi[..w], &pi[w..2 * w], &pi[2 * w..]);
        let (oj, tj, cj) = (&pj[..w], &pj[w..2 * w], &pj[2 * w..]);
        let s = (and_count(oi, oj, popcnt) + and_count(oi, tj, popcnt) + and_count(ti, oj, popcnt) + and_count(ti, tj, popcnt)) as f64;
        let (ai, aj) = (self.avg[i], self.avg[j]);
        let num = if self.complete[i] && self.complete[j] {
            s - self.n as f64 * ai * aj
        } else {
            let sgi = (and_count(oi, cj, popcnt) + and_count(ti, cj, popcnt)) as f64;
            let sgj = (and_count(oj, ci, popcnt) + and_count(tj, ci, popcnt)) as f64;
            let nij = and_count(ci, cj, popcnt) as f64;
            s - aj * sgi - ai * sgj + ai * aj * nij
        };
        num / (self.denom[i] * self.denom[j]) / self.n as f64
    }

    /// `nextSNPs(b)`: the next `b` SNPs standardised, column after column (`n` values each):
    /// missing calls take the mean, then `(x - mean) / std`.
    fn next_snps(&self, current: &mut usize, b: usize) -> Vec<f64> {
        if !self.planes.is_empty() { *current += b; return Vec::new(); }
        let n = self.n;
        let mut y = vec![0.0f64; n * b];
        let mut x = vec![0.0f64; n];
        for j in 0..b {
            let g = &self.geno[(*current + j) * n..(*current + j + 1) * n];
            let present: Vec<f64> = g.iter().filter(|&&v| v != 9).map(|&v| v as f64).collect();
            let avg = pairwise_sum(&present) / present.len() as f64;
            for (xi, &v) in x.iter_mut().zip(g) { *xi = if v == 9 { avg } else { v as f64 }; }
            // numpy.std: the mean of the completed column, the squared deviations, their mean, the root
            let mean = pairwise_sum(&x) / n as f64;
            let var = pairwise_by(n, &|i| { let d = x[i] - mean; d * d }) / n as f64;
            let mut denom = var.sqrt();
            if denom == 0.0 { denom = 1.0; }
            for (yi, &xi) in y[j * n..(j + 1) * n].iter_mut().zip(&x) { *yi = (xi - avg) / denom; }
        }
        *current += b;
        y
    }

    /// `ldScoreVarBlocks(block_left, c, annot)`: the LD scores of every SNP with every
    /// annotation (`annot`: m rows of `n_a` values, or None for one annotation of ones).
    /// Returns m rows of n_a values.
    pub fn ld_score_var_blocks(&self, block_left: &[usize], c_in: usize, annot: Option<(&[f64], usize)>) -> Result<Vec<f64>, String> {
        let (m, n) = (self.m, self.n);
        let nf = n as f64;
        let denom = if n > 2 { (n - 2) as f64 } else { nf };
        let func = |x: f64| { let sq = x * x; sq - (1.0 - sq) / denom };
        let mut c = c_in;
        let block_sizes: Vec<usize> = (0..m).map(|i| (((i - block_left[i]) as f64 / c as f64).ceil() * c as f64) as usize).collect();
        let ones;
        let (annot, n_a): (&[f64], usize) = match annot {
            Some((a, k)) => { if a.len() != m * k { return Err("ValueError: Incorrect number of SNPs in annot".into()); } (a, k) }
            None => { ones = vec![1.0f64; m]; (&ones, 1) }
        };
        let mut cor_sum = vec![0.0f64; m * n_a];
        // b = index of first SNP for which SNP 0 is not included in LD Score
        let mut b = match block_left.iter().position(|&v| v > 0) { Some(0) | None => m, Some(k) => k };
        // (numpy.any(b) of the tuple of indices is false when the first such index is 0)
        b = ((b as f64 / c as f64).ceil() * c as f64) as usize;
        if b > m { c = 1; b = m; }
        let mut current = self.current;
        let mut l_a = 0usize;
        let a_mat = self.next_snps(&mut current, b);                              // n x b, column-major
        let mut b_mat: Vec<f64> = Vec::new();                       // n x c
        // rfunc[i, j] for i in A, j in B, row-major b x c. Every element is the sum over the
        // individuals, in their order, of a[l, i] * (b[l, j] / n), as the reference BLAS adds it.
        // The loops are arranged so that one individual is added to a whole row at a time (the
        // order within each element is unchanged), and the rows are shared among the threads.
        let counts = !self.planes.is_empty();
        #[cfg(target_arch = "x86_64")]
        let popcnt = std::arch::is_x86_feature_detected!("popcnt");
        #[cfg(not(target_arch = "x86_64"))]
        let popcnt = false;
        let this: &Bed = self;
        // the default mode: the same b x c block from the counts of SNPs first_a.. and first_b..
        let cross_counts = |first_a: usize, na: usize, first_b: usize, nb: usize| -> Vec<f64> {
            let mut r = vec![0.0f64; na * nb];
            if nb == 0 { return r; }
            use rayon::prelude::*;
            r.par_chunks_mut(nb).enumerate().for_each(|(i, row)| { for (j, rj) in row.iter_mut().enumerate() { *rj = func(this.corr_counts(first_a + i, first_b + j, popcnt)); } });
            r
        };
        #[cfg(target_arch = "x86_64")]
        let avx2 = std::arch::is_x86_feature_detected!("avx2");
        #[cfg(not(target_arch = "x86_64"))]
        let avx2 = false;
        let cross = |a: &[f64], na: usize, bm: &[f64], nb: usize| -> Vec<f64> {
            let mut bdiv = vec![0.0f64; n * nb];                    // individuals by SNPs of B
            for j in 0..nb { for l in 0..n { bdiv[l * nb + j] = bm[j * n + l] / nf; } }
            let mut r = vec![0.0f64; na * nb];
            if nb == 0 { return r; }
            use rayon::prelude::*;
            r.par_chunks_mut(nb).enumerate().for_each(|(i, row)| {
                let ai = &a[i * n..(i + 1) * n];
                add_individuals(row, ai, &bdiv, nb, avx2);
                for rj in row.iter_mut() { *rj = func(*rj); }
            });
            r
        };
        let zero_rows = |lo: usize, k: usize| annot[lo * n_a..(lo + k) * n_a].iter().all(|&v| v == 0.0);
        for l_b in (0..b).step_by(c) {
            let cc = c.min(b - l_b);
            let bm = if counts { Vec::new() } else { a_mat[l_b * n..(l_b + cc) * n].to_vec() };
            let r = if counts { cross_counts(0, b, l_b, cc) } else { cross(&a_mat, b, &bm, cc) };
            // cor_sum[l_A:l_A+b, :] += dot(rfuncAB, annot[l_B:l_B+c, :])
            for i in 0..b { for a in 0..n_a { let mut s = 0.0f64; for k in 0..cc { s += r[i * cc + k] * annot[(l_b + k) * n_a + a]; } cor_sum[(l_a + i) * n_a + a] += s; } }
            b_mat = bm;
        }
        let b0 = b;
        let (mut a_buf, mut a_off) = (a_mat, 0usize);
        let md = c * (m / c);
        let end = if md != m { md + 1 } else { md };
        let prof = std::env::var("LDSC_FAST_PROFILE").is_ok();
        let (mut t_snps, mut t_cross, mut t_acc, mut t_shift) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let mut l_b = b0;
        while l_b < end {
            let t0 = std::time::Instant::now();
            let old_b = b;
            b = block_sizes[l_b];
            // A is kept as the columns a_off.. of a_buf: SNPs leave at the front and arrive at the
            // back without the rest being copied each time
            if l_b > b0 && b > 0 {
                // A = hstack((A[:, old_b - b + c:old_b], B))
                let from = old_b + c - b;
                a_off += from;
                a_buf.extend_from_slice(&b_mat);
                l_a += old_b + c - b;
            } else if l_b == b0 && b > 0 {
                a_off += b0 - b;
                l_a = b0 - b;
            } else if b == 0 {
                a_buf.clear();
                a_off = 0;
                l_a = l_b;
            }
            if !counts && a_off > 4096 && a_off * n * 2 > a_buf.len() { a_buf.drain(..a_off * n); a_off = 0; }
            let a_mat: &[f64] = if counts { &[] } else { &a_buf[a_off * n..(a_off + b) * n] };
            if l_b == md { c = m - md; }
            t_shift += t0.elapsed().as_secs_f64(); let t0 = std::time::Instant::now();
            b_mat = self.next_snps(&mut current, c);
            t_snps += t0.elapsed().as_secs_f64();
            let (p1, p2) = (zero_rows(l_a, b), zero_rows(l_b, c));
            if !(p1 && p2) {
                let t0 = std::time::Instant::now();
                let r = if counts { cross_counts(l_a, b, l_b, c) } else { cross(a_mat, b, &b_mat, c) };
                t_cross += t0.elapsed().as_secs_f64(); let t0 = std::time::Instant::now();
                for i in 0..b { for a in 0..n_a { let mut s = 0.0f64; for k in 0..c { s += r[i * c + k] * annot[(l_b + k) * n_a + a]; } cor_sum[(l_a + i) * n_a + a] += s; } }
                // cor_sum[l_B:l_B+c, :] += dot(annot[l_A:l_A+b, :].T, rfuncAB).T
                for k in 0..c { for a in 0..n_a { let mut s = 0.0f64; for i in 0..b { s += annot[(l_a + i) * n_a + a] * r[i * c + k]; } cor_sum[(l_b + k) * n_a + a] += s; } }
                let rbb = if counts { cross_counts(l_b, c, l_b, c) } else { cross(&b_mat, c, &b_mat, c) };
                for i in 0..c { for a in 0..n_a { let mut s = 0.0f64; for k in 0..c { s += rbb[i * c + k] * annot[(l_b + k) * n_a + a]; } cor_sum[(l_b + i) * n_a + a] += s; } }
                t_acc += t0.elapsed().as_secs_f64();
            }
            l_b += c;
        }
        if prof { eprintln!("profile: shifting A {t_shift:.1} s, standardising {t_snps:.1} s, products {t_cross:.1} s, sums with annotations {t_acc:.1} s"); }
        Ok(cor_sum)
    }
}
