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
    /// per SNP: the individuals without a call, the sum of the genotypes
    miss: Vec<Vec<u32>>,
    total_g: Vec<u32>,
    /// 1 / denom, so that the default mode multiplies where the exact mode divides
    rden: Vec<f64>,
}

static T_TABLES: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
static N_ROWS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
static T_GATHER: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
static T_CROSS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
/// Individuals per group of the lookup tables.
const GB: usize = 8;
/// Table rows are added as bytes and moved to wider sums before a byte can overflow: a row
/// adds at most 2 * GB per lookup, two lookups per group.
const FLUSH: usize = 255 / (4 * GB);

/// The sums over the individuals of SNP `i` (its three bit sets in `pi`): acc[0..nb] the
/// products of genotypes with each SNP of the chunk; if not `simple`, then the genotypes of
/// `i` over the calls of the other, the genotypes of the other over the calls of `i`, and the
/// common calls.
#[inline]
fn gather(pi: &[u64], w: usize, nb: usize, t: &ChunkTables, acc: &mut [u32]) {
    let (sub, per_word, st) = (1usize << GB, 64 / GB, t.st);
    let mut small = [0u64; 32];
    let mut small_vec;
    let small: &mut [u64] = if st <= 32 { &mut small[..st] } else { small_vec = vec![0u64; st]; &mut small_vec };
    let mut pending = 0usize;
    for grp in 0..t.groups {
        let shift = GB * (grp % per_word);
        let (o, tw) = (((pi[grp / per_word] >> shift) & (sub as u64 - 1)) as usize, ((pi[w + grp / per_word] >> shift) & (sub as u64 - 1)) as usize);
        let base = grp * sub * st;
        let (a, b) = (&t.g[base + o * st..base + o * st + st], &t.g[base + tw * st..base + tw * st + st]);
        for q in 0..st { small[q] += a[q] + b[q]; }
        pending += 1;
        if pending == FLUSH || grp + 1 == t.groups {
            for j in 0..nb { acc[j] += ((small[j / 8] >> (8 * (j % 8))) & 0xff) as u32; }
            for v in small.iter_mut() { *v = 0; }
            pending = 0;
        }
    }
}
/// The same sums with 256-bit registers: byte counters, 32 SNPs to a register. Integer
/// additions, so the sums are those of `gather`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn gather_avx2(pi: &[u64], w: usize, nb: usize, t: &ChunkTables, acc: &mut [u32]) {
    // 16-bit sums hold up to 4 n: beyond that, and for very long chunks, the plain path
    if t.groups * GB > 16000 { return gather(pi, w, nb, t, acc); }
    match t.st / 4 {
        1 => gather_avx2_n::<1>(pi, w, nb, t, acc),
        2 => gather_avx2_n::<2>(pi, w, nb, t, acc),
        3 => gather_avx2_n::<3>(pi, w, nb, t, acc),
        4 => gather_avx2_n::<4>(pi, w, nb, t, acc),
        _ => gather(pi, w, nb, t, acc),
    }
}
/// For a chunk of up to 32 * NV SNPs. The number of registers is known when this is compiled,
/// so the running sums stay in registers over the whole pass.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn gather_avx2_n<const NV: usize>(pi: &[u64], w: usize, nb: usize, t: &ChunkTables, acc: &mut [u32]) {
    use std::arch::x86_64::*;
    let (sub, per_word, st) = (1usize << GB, 64 / GB, t.st);
    let mut wide = [[_mm256_setzero_si256(); 2]; NV];       // 16 SNPs to a register
    let g = t.g.as_ptr();
    let mut grp = 0usize;
    while grp < t.groups {
        let end = (grp + FLUSH).min(t.groups);
        let mut v = [_mm256_setzero_si256(); NV];
        // one word of each bit set, then its groups in turn
        while grp < end {
            let (mut wo, mut wt) = (*pi.get_unchecked(grp / per_word), *pi.get_unchecked(w + grp / per_word));
            let first = grp % per_word;
            wo >>= GB * first; wt >>= GB * first;
            let stop = (grp - first + per_word).min(end);
            while grp < stop {
                let (o, tw) = ((wo & (sub as u64 - 1)) as usize, (wt & (sub as u64 - 1)) as usize);
                wo >>= GB; wt >>= GB;
                let row = g.add(grp * sub * st);
                let (pa, pb) = (row.add(o * st) as *const __m256i, row.add(tw * st) as *const __m256i);
                for k in 0..NV { v[k] = _mm256_add_epi8(v[k], _mm256_add_epi8(_mm256_loadu_si256(pa.add(k)), _mm256_loadu_si256(pb.add(k)))); }
                grp += 1;
            }
        }
        for k in 0..NV {
            wide[k][0] = _mm256_add_epi16(wide[k][0], _mm256_cvtepu8_epi16(_mm256_castsi256_si128(v[k])));
            wide[k][1] = _mm256_add_epi16(wide[k][1], _mm256_cvtepu8_epi16(_mm256_extracti128_si256(v[k], 1)));
        }
    }
    let mut out = [0u16; 128];
    for k in 0..NV { for h in 0..2 { _mm256_storeu_si256(out.as_mut_ptr().add(32 * k + 16 * h) as *mut __m256i, wide[k][h]); } }
    for j in 0..nb { acc[j] = out[j] as u32; }
}

/// From the sums of products to correlations, where no call is missing: the same operations
/// in the same order for every pair, whatever the width of the registers.
#[inline(always)]
fn row_tail(row: &mut [f64], acc: &[u32], avg: &[f64], rden: &[f64], nai: f64, ri: f64, inv_n: f64) {
    for (((r, &s), &a), &d) in row.iter_mut().zip(acc).zip(avg).zip(rden) { *r = (s as f64 - nai * a) * ri * d * inv_n; }
}
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn row_tail_avx2(row: &mut [f64], acc: &[u32], avg: &[f64], rden: &[f64], nai: f64, ri: f64, inv_n: f64) { row_tail(row, acc, avg, rden, nai, ri, inv_n) }

/// `out[i, a] += sum over k of r[i, k] * w[k, a]`, each sum over k in order (the row sums of
/// `dot(r, w)`); four rows are carried at a time, which changes no sum.
fn add_row_dots(out: &mut [f64], r: &[f64], nrow: usize, c: usize, w: &[f64], n_a: usize) {
    if c == 0 { return; }
    for a in 0..n_a {
        let mut i = 0;
        while i + 4 <= nrow {
            let (r0, r1, r2, r3) = (&r[i * c..(i + 1) * c], &r[(i + 1) * c..(i + 2) * c], &r[(i + 2) * c..(i + 3) * c], &r[(i + 3) * c..(i + 4) * c]);
            let (mut s0, mut s1, mut s2, mut s3) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
            for k in 0..c { let x = w[k * n_a + a]; s0 += r0[k] * x; s1 += r1[k] * x; s2 += r2[k] * x; s3 += r3[k] * x; }
            out[i * n_a + a] += s0; out[(i + 1) * n_a + a] += s1; out[(i + 2) * n_a + a] += s2; out[(i + 3) * n_a + a] += s3;
            i += 4;
        }
        while i < nrow { let mut s = 0.0f64; for k in 0..c { s += r[i * c + k] * w[k * n_a + a]; } out[i * n_a + a] += s; i += 1; }
    }
}
/// `out[k, a] += sum over i of w[i, a] * r[i, k]`, each sum over i in order (the column sums):
/// the rows of r are added one after the other to all columns at once.
fn add_col_dots(out: &mut [f64], r: &[f64], nrow: usize, c: usize, w: &[f64], n_a: usize, tmp: &mut Vec<f64>) {
    if c == 0 { return; }
    for a in 0..n_a {
        tmp.clear(); tmp.resize(c, 0.0);
        for i in 0..nrow { let x = w[i * n_a + a]; for (t, &v) in tmp.iter_mut().zip(&r[i * c..(i + 1) * c]) { *t += x * v; } }
        for k in 0..c { out[k * n_a + a] += tmp[k]; }
    }
}

/// The lookup tables of one chunk of SNPs (see `Bed::chunk_tables`).
struct ChunkTables { g: Vec<u64>, groups: usize, st: usize, all_complete: bool }

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "popcnt")]
unsafe fn and_count_popcnt(a: &[u64], b: &[u64]) -> u32 { let mut c = 0u32; for (x, y) in a.iter().zip(b) { c += (x & y).count_ones(); } c }
fn and_count_plain(a: &[u64], b: &[u64]) -> u32 { let mut c = 0u32; for (x, y) in a.iter().zip(b) { c += (x & y).count_ones(); } c }
/// `row[j] += a[l] * b[l, j]` for every individual l in order: one multiplication and one
/// addition per element, never fused, so wider registers give the same bits. `st` is the
/// length of a row of `bdiv` (the SNPs of the chunk, padded to a multiple of four).
#[inline(always)]
fn add_individuals_body(row: &mut [f64], ai: &[f64], bdiv: &[f64], st: usize) {
    let nb = row.len();
    for (l, &x) in ai.iter().enumerate() {
        let bl = &bdiv[l * st..l * st + nb];
        for (rj, &bj) in row.iter_mut().zip(bl) { *rj += x * bj; }
    }
}
/// The same with the running sums of up to 52 SNPs kept in 13 registers of 256 bits: the
/// multiplication and the addition are separate instructions, in the same order per element.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn add_individuals_avx2(row: &mut [f64], ai: &[f64], bdiv: &[f64], st: usize) {
    use std::arch::x86_64::*;
    let nv = st / 4;
    if nv > 13 || nv == 0 { return add_individuals_body(row, ai, bdiv, st); }
    let mut acc = [_mm256_setzero_pd(); 13];
    let b = bdiv.as_ptr();
    macro_rules! pass { ($($k:literal)*) => {
        for (l, &x) in ai.iter().enumerate() {
            let xv = _mm256_set1_pd(x);
            let p = b.add(l * st);
            $( if $k < nv { acc[$k] = _mm256_add_pd(acc[$k], _mm256_mul_pd(xv, _mm256_loadu_pd(p.add(4 * $k)))); } )*
        }
    } }
    pass!(0 1 2 3 4 5 6 7 8 9 10 11 12);
    let mut out = [0.0f64; 52];
    for k in 0..nv { _mm256_storeu_pd(out.as_mut_ptr().add(4 * k), acc[k]); }
    // the sums started from zero: adding them to the row (zero as well) changes nothing but -0
    for (rj, o) in row.iter_mut().zip(out.iter()) { *rj += *o; }
}
#[inline]
fn add_individuals(row: &mut [f64], ai: &[f64], bdiv: &[f64], st: usize, avx2: bool) {
    #[cfg(target_arch = "x86_64")]
    { if avx2 { return unsafe { add_individuals_avx2(row, ai, bdiv, st) }; } }
    let _ = avx2;
    add_individuals_body(row, ai, bdiv, st)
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
        let mut bed = Bed { geno: Vec::new(), m: 0, n: n_new, kept_snps: Vec::new(), freq: Vec::new(), maf: Vec::new(), current: 0, planes: Vec::new(), words: n_new.div_ceil(64), avg: Vec::new(), denom: Vec::new(), complete: Vec::new(), miss: Vec::new(), total_g: Vec::new(), rden: Vec::new() };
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
        self.avg.push(avg); self.denom.push(denom); self.rden.push(1.0 / denom);
        let start = self.planes.len();
        self.planes.resize(start + 3 * w, 0);
        let p = &mut self.planes[start..];
        let (mut miss, mut total) = (Vec::new(), 0u32);
        for (l, &v) in g.iter().enumerate() {
            let bit = 1u64 << (l % 64);
            if v == 9 { miss.push(l as u32); continue; }
            p[2 * w + l / 64] |= bit;
            if v >= 1 { p[l / 64] |= bit; }
            if v == 2 { p[w + l / 64] |= bit; }
            total += v as u32;
        }
        self.complete.push(miss.is_empty());
        self.miss.push(miss);
        self.total_g.push(total);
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
        num * self.rden[i] * self.rden[j] * (1.0 / self.n as f64)
    }

    /// For a chunk of `nb` SNPs starting at `first`: for every group of `GB` individuals and
    /// every subset of the group, the sum over the subset of the genotypes of each SNP of the
    /// chunk, one byte per SNP, eight SNPs to a 64-bit word. The sum of the products of the
    /// genotypes of any SNP with those of the chunk is then two table rows per group (its
    /// individuals with at least one copy, and with two), added word by word: a byte never
    /// overflows before it is moved to a wider sum (`FLUSH`), so no carry crosses SNPs.
    fn chunk_tables(&self, first: usize, nbp: usize) -> ChunkTables {
        let (n, w) = (self.n, self.words);
        let (sub, per_word) = (1usize << GB, 64 / GB);
        let groups = n.div_ceil(GB);
        let st = nbp.div_ceil(32) * 4;                          // words per table row: whole 256-bit vectors
        let mut g = vec![0u64; groups * sub * st];
        let mut gl = vec![0u64; GB * st];
        for grp in 0..groups {
            for v in gl.iter_mut() { *v = 0; }
            for (j, snp) in (first..first + nbp).enumerate() {
                let pl3 = &self.planes[snp * 3 * w..(snp + 1) * 3 * w];
                let part = |plane: usize| (pl3[plane * w + grp / per_word] >> (GB * (grp % per_word))) & (sub as u64 - 1);
                let (o, t) = (part(0), part(1));
                for k in 0..GB { gl[k * st + j / 8] |= (((o >> k) & 1) + ((t >> k) & 1)) << (8 * (j % 8)); }
            }
            let tg = &mut g[grp * sub * st..(grp + 1) * sub * st];
            for mask in 1usize..sub {
                let low = mask.trailing_zeros() as usize;
                let rest = mask & (mask - 1);
                for q in 0..st { tg[mask * st + q] = tg[rest * st + q] + gl[low * st + q]; }
            }
        }
        ChunkTables { g, groups, st, all_complete: (first..first + nbp).all(|j| self.complete[j]) }
    }

    /// The genotype of SNP `snp` for individual `l` (0 where there is no call).
    #[inline]
    fn geno_at(&self, snp: usize, l: u32) -> u32 {
        let w = self.words;
        let q = &self.planes[snp * 3 * w..];
        let (k, b) = ((l / 64) as usize, l % 64);
        (((q[k] >> b) & 1) + ((q[w + k] >> b) & 1)) as u32
    }

    /// The correlations of SNP `i` with the `nb` SNPs of a chunk, from its tables: the same
    /// counts as `corr_counts` takes pair by pair, and the same arithmetic on them. Missing
    /// calls are few, and their part of the counts is taken from the lists of the individuals
    /// without a call.
    fn row_from_tables(&self, i: usize, first_b: usize, nb: usize, t: &ChunkTables, acc: &mut [u32], row: &mut [f64], avx2: bool) {
        let w = self.words;
        let pi = &self.planes[i * 3 * w..(i + 1) * 3 * w];
        for v in acc.iter_mut() { *v = 0; }
        #[cfg(target_arch = "x86_64")]
        { if avx2 { unsafe { gather_avx2(pi, w, nb, t, acc) } } else { gather(pi, w, nb, t, acc) } }
        #[cfg(not(target_arch = "x86_64"))]
        { let _ = avx2; gather(pi, w, nb, t, acc) }
        let (ai, ri, nf) = (self.avg[i], self.rden[i], self.n as f64);
        let inv_n = 1.0 / nf;
        let (mi, ci) = (&self.miss[i], self.complete[i]);
        if ci && t.all_complete {
            // the common case, without a branch: a few multiplications per pair
            let (avg, rden) = (&self.avg[first_b..first_b + nb], &self.rden[first_b..first_b + nb]);
            let nai = nf * ai;
            #[cfg(target_arch = "x86_64")]
            { if avx2 { unsafe { row_tail_avx2(row, acc, avg, rden, nai, ri, inv_n) }; return; } }
            row_tail(row, acc, avg, rden, nai, ri, inv_n);
            return;
        }
        for j in 0..nb {
            let snp = first_b + j;
            let (aj, s) = (self.avg[snp], acc[j] as f64);
            let num = if ci && self.complete[snp] {
                s - nf * ai * aj
            } else {
                let mj = &self.miss[snp];
                // the genotypes of i over the calls of j, of j over the calls of i, and the common calls
                let sgi = self.total_g[i] - mj.iter().map(|&l| self.geno_at(i, l)).sum::<u32>();
                let sgj = self.total_g[snp] - mi.iter().map(|&l| self.geno_at(snp, l)).sum::<u32>();
                let cj = &self.planes[snp * 3 * w + 2 * w..(snp + 1) * 3 * w];
                let both_missing = mi.iter().filter(|&&l| (cj[(l / 64) as usize] >> (l % 64)) & 1 == 0).count();
                let nij = self.n - mi.len() - mj.len() + both_missing;
                s - aj * sgi as f64 - ai * sgj as f64 + ai * aj * nij as f64
            };
            row[j] = num * ri * self.rden[snp] * inv_n;
        }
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
        #[cfg(target_arch = "x86_64")]
        let avx2 = std::arch::is_x86_feature_detected!("avx2") && std::env::var("LDSC_FAST_NO_AVX2").is_err();
        #[cfg(not(target_arch = "x86_64"))]
        let avx2 = false;
        let counts = !self.planes.is_empty();
        #[cfg(target_arch = "x86_64")]
        let popcnt = std::arch::is_x86_feature_detected!("popcnt");
        #[cfg(not(target_arch = "x86_64"))]
        let popcnt = false;
        let this: &Bed = self;
        // the default mode: the same b x c block from the counts of SNPs first_a.. and first_b..
        let plain_counts = std::env::var("LDSC_FAST_PLAIN").is_ok();
        let last_tables: std::cell::RefCell<Option<(usize, usize, std::sync::Arc<ChunkTables>)>> = std::cell::RefCell::new(None);
        let cross_counts = |first_a: usize, na: usize, first_b: usize, nb: usize| -> Vec<f64> {
            let mut r = vec![0.0f64; na * nb];
            if nb == 0 { return r; }
            use rayon::prelude::*;
            if plain_counts {
                // the plain path: every pair by itself, from population counts
                let inv_denom = 1.0 / denom;
                r.par_chunks_mut(nb).enumerate().for_each(|(i, row)| { for (j, rj) in row.iter_mut().enumerate() { let x = this.corr_counts(first_a + i, first_b + j, popcnt); let sq = x * x; *rj = sq - (1.0 - sq) * inv_denom; } });
                return r;
            }
            let t0 = std::time::Instant::now();
            let t_all = std::time::Instant::now();
            let inv_denom = 1.0 / denom;
            let func_counts = |x: f64| { let sq = x * x; sq - (1.0 - sq) * inv_denom };
            // a chunk is met twice in a row (against the window before it, then against itself): its tables are kept
            let cached = { let c = last_tables.borrow(); match &*c { Some((fb, n2, t)) if *fb == first_b && *n2 == nb => Some(t.clone()), _ => None } };
            let tables = match cached { Some(t) => t, None => { let t = std::sync::Arc::new(this.chunk_tables(first_b, nb)); *last_tables.borrow_mut() = Some((first_b, nb, t.clone())); t } };
            let tables: &ChunkTables = &tables;
            T_TABLES.fetch_add(t0.elapsed().as_nanos() as u64, std::sync::atomic::Ordering::Relaxed);
            N_ROWS.fetch_add(na as u64, std::sync::atomic::Ordering::Relaxed);
            r.par_chunks_mut(nb * 64).enumerate().for_each_init(|| vec![0u32; nb], |acc, (blk, rows)| {
                for (k, row) in rows.chunks_mut(nb).enumerate() {
                    this.row_from_tables(first_a + blk * 64 + k, first_b, nb, tables, acc, row, avx2);
                    for rj in row.iter_mut() { *rj = func_counts(*rj); }
                }
            });
            T_CROSS.fetch_add(t_all.elapsed().as_nanos() as u64, std::sync::atomic::Ordering::Relaxed);
            r
        };
        let cross = |a: &[f64], na: usize, bm: &[f64], nb: usize| -> Vec<f64> {
            let st = nb.div_ceil(4) * 4;                            // a row of bdiv, padded to whole registers
            let mut bdiv = vec![0.0f64; n * st];                    // individuals by SNPs of B
            for j in 0..nb { for l in 0..n { bdiv[l * st + j] = bm[j * n + l] / nf; } }
            let mut r = vec![0.0f64; na * nb];
            if nb == 0 { return r; }
            use rayon::prelude::*;
            r.par_chunks_mut(nb * 16).enumerate().for_each(|(blk, rows)| {
                for (k, row) in rows.chunks_mut(nb).enumerate() {
                    let i = blk * 16 + k;
                    let ai = &a[i * n..(i + 1) * n];
                    add_individuals(row, ai, &bdiv, st, avx2);
                    for rj in row.iter_mut() { *rj = func(*rj); }
                }
            });
            r
        };
        let zero_rows = |lo: usize, k: usize| annot[lo * n_a..(lo + k) * n_a].iter().all(|&v| v == 0.0);
        for l_b in (0..b).step_by(c) {
            let cc = c.min(b - l_b);
            let bm = if counts { Vec::new() } else { a_mat[l_b * n..(l_b + cc) * n].to_vec() };
            let r = if counts { cross_counts(0, b, l_b, cc) } else { cross(&a_mat, b, &bm, cc) };
            // cor_sum[l_A:l_A+b, :] += dot(rfuncAB, annot[l_B:l_B+c, :])
            add_row_dots(&mut cor_sum[l_a * n_a..(l_a + b) * n_a], &r, b, cc, &annot[l_b * n_a..(l_b + cc) * n_a], n_a);
            b_mat = bm;
        }
        let b0 = b;
        let (mut a_buf, mut a_off) = (a_mat, 0usize);
        let md = c * (m / c);
        let end = if md != m { md + 1 } else { md };
        let prof = std::env::var("LDSC_FAST_PROFILE").is_ok();
        let (mut t_snps, mut t_cross, mut t_acc, mut t_shift) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let mut l_b = b0;
        let mut tmp: Vec<f64> = Vec::new();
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
                add_row_dots(&mut cor_sum[l_a * n_a..(l_a + b) * n_a], &r, b, c, &annot[l_b * n_a..(l_b + c) * n_a], n_a);
                // cor_sum[l_B:l_B+c, :] += dot(annot[l_A:l_A+b, :].T, rfuncAB).T
                add_col_dots(&mut cor_sum[l_b * n_a..(l_b + c) * n_a], &r, b, c, &annot[l_a * n_a..(l_a + b) * n_a], n_a, &mut tmp);
                let rbb = if counts { cross_counts(l_b, c, l_b, c) } else { cross(&b_mat, c, &b_mat, c) };
                add_row_dots(&mut cor_sum[l_b * n_a..(l_b + c) * n_a], &rbb, c, c, &annot[l_b * n_a..(l_b + c) * n_a], n_a);
                t_acc += t0.elapsed().as_secs_f64();
            }
            l_b += c;
        }
        if prof { let inc = self.complete.iter().filter(|c| !**c).count(); let tot: usize = self.miss.iter().map(|m| m.len()).sum(); eprintln!("profile: {} of {} SNPs have missing calls, {:.1} on average among those", inc, self.m, tot as f64 / inc.max(1) as f64); }
        if prof { eprintln!("profile: whole cross_counts {:.1} s, of it gathering {:.1} s", T_CROSS.load(std::sync::atomic::Ordering::Relaxed) as f64 / 1e9, T_GATHER.load(std::sync::atomic::Ordering::Relaxed) as f64 / 1e9); }
        if prof { eprintln!("profile: building tables {:.1} s, {} rows", T_TABLES.load(std::sync::atomic::Ordering::Relaxed) as f64 / 1e9, N_ROWS.load(std::sync::atomic::Ordering::Relaxed)); }
        if prof { eprintln!("profile: shifting A {t_shift:.1} s, standardising {t_snps:.1} s, products {t_cross:.1} s, sums with annotations {t_acc:.1} s"); }
        Ok(cor_sum)
    }
}
