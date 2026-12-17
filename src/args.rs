// SPDX-License-Identifier: GPL-3.0-or-later
// Part of ldsc_fast (https://github.com/fast-genetics/ldsc_fast). See LICENSE and THIRD_PARTY.md.
//! The command lines of ldsc.py, munge_sumstats.py and make_annot.py as Python's argparse
//! reads them, and the "Call:" header the originals write from them.
use fast_numpy::text::repr_float;

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Kind { Str, Int, Float, Flag }

#[derive(Clone, PartialEq, Debug)]
pub enum Val { None, Str(String), Int(i64), Float(f64), Bool(bool) }

impl Val {
    /// Python's `str(value)`.
    pub fn py_str(&self) -> String {
        match self {
            Val::None => "None".into(),
            Val::Str(s) => s.clone(),
            Val::Int(i) => i.to_string(),
            Val::Float(f) => repr_float(*f),
            Val::Bool(b) => if *b { "True".into() } else { "False".into() },
        }
    }
}

pub struct Spec { pub flag: &'static str, pub kind: Kind, pub default: Val }
const fn s(flag: &'static str, kind: Kind, default: Val) -> Spec { Spec { flag, kind, default } }
use Kind::*;

pub fn ldsc_specs() -> Vec<Spec> {
    vec![
        s("--out", Str, Val::Str(String::new())), s("--bfile", Str, Val::None), s("--l2", Flag, Val::Bool(false)), s("--extract", Str, Val::None), s("--keep", Str, Val::None),
        s("--ld-wind-snps", Int, Val::None), s("--ld-wind-kb", Float, Val::None), s("--ld-wind-cm", Float, Val::None), s("--print-snps", Str, Val::None), s("--annot", Str, Val::None),
        s("--thin-annot", Flag, Val::Bool(false)), s("--cts-bin", Str, Val::None), s("--cts-breaks", Str, Val::None), s("--cts-names", Str, Val::None), s("--per-allele", Flag, Val::Bool(false)),
        s("--pq-exp", Float, Val::None), s("--no-print-annot", Flag, Val::Bool(false)), s("--maf", Float, Val::None), s("--h2", Str, Val::None), s("--h2-cts", Str, Val::None), s("--rg", Str, Val::None),
        s("--ref-ld", Str, Val::None), s("--ref-ld-chr", Str, Val::None), s("--w-ld", Str, Val::None), s("--w-ld-chr", Str, Val::None), s("--overlap-annot", Flag, Val::Bool(false)),
        s("--print-coefficients", Flag, Val::Bool(false)), s("--frqfile", Str, Val::None), s("--frqfile-chr", Str, Val::None), s("--no-intercept", Flag, Val::Bool(false)),
        s("--intercept-h2", Str, Val::None), s("--intercept-gencov", Str, Val::None), s("--M", Str, Val::None), s("--two-step", Float, Val::None), s("--chisq-max", Float, Val::None),
        s("--ref-ld-chr-cts", Str, Val::None), s("--print-all-cts", Flag, Val::Bool(false)), s("--print-cov", Flag, Val::Bool(false)), s("--print-delete-vals", Flag, Val::Bool(false)),
        s("--chunk-size", Int, Val::Int(50)), s("--pickle", Flag, Val::Bool(false)), s("--yes-really", Flag, Val::Bool(false)), s("--invert-anyway", Flag, Val::Bool(false)),
        s("--n-blocks", Int, Val::Int(200)), s("--not-M-5-50", Flag, Val::Bool(false)), s("--return-silly-things", Flag, Val::Bool(false)), s("--no-check-alleles", Flag, Val::Bool(false)),
        s("--samp-prev", Str, Val::None), s("--pop-prev", Str, Val::None),
    ]
}
pub fn munge_specs() -> Vec<Spec> {
    vec![
        s("--sumstats", Str, Val::None), s("--N", Float, Val::None), s("--N-cas", Float, Val::None), s("--N-con", Float, Val::None), s("--out", Str, Val::None),
        s("--info-min", Float, Val::Float(0.9)), s("--maf-min", Float, Val::Float(0.01)), s("--daner", Flag, Val::Bool(false)), s("--daner-n", Flag, Val::Bool(false)),
        s("--no-alleles", Flag, Val::Bool(false)), s("--merge-alleles", Str, Val::None), s("--n-min", Float, Val::None), s("--chunksize", Int, Val::Float(5e6)), s("--snp", Str, Val::None),
        s("--N-col", Str, Val::None), s("--N-cas-col", Str, Val::None), s("--N-con-col", Str, Val::None), s("--a1", Str, Val::None), s("--a2", Str, Val::None), s("--p", Str, Val::None),
        s("--frq", Str, Val::None), s("--signed-sumstats", Str, Val::None), s("--info", Str, Val::None), s("--info-list", Str, Val::None), s("--nstudy", Str, Val::None),
        s("--nstudy-min", Float, Val::None), s("--ignore", Str, Val::None), s("--a1-inc", Flag, Val::Bool(false)), s("--keep-maf", Flag, Val::Bool(false)),
    ]
}
pub fn annot_specs() -> Vec<Spec> {
    vec![
        s("--gene-set-file", Str, Val::None), s("--gene-coord-file", Str, Val::Str("ENSG_coord.txt".into())), s("--windowsize", Int, Val::None), s("--bed-file", Str, Val::None),
        s("--nomerge", Flag, Val::Bool(false)), s("--bimfile", Str, Val::None), s("--annot-file", Str, Val::None),
    ]
}

pub struct Args { pub specs: Vec<Spec>, pub vals: Vec<Val> }

// Python's int() and float() allow a single underscore between digits.
fn py_number<T: std::str::FromStr>(text: &str) -> Option<T> {
    let t = text.trim();
    let bytes = t.as_bytes();
    for (i, _) in t.match_indices('_') {
        if i == 0 || !bytes[i - 1].is_ascii_digit() || !bytes.get(i + 1).is_some_and(u8::is_ascii_digit) {
            return None;
        }
    }
    t.replace('_', "").parse().ok()
}

// argparse decides whether a separate token is an option before type conversion.
// Its negative-number pattern accepts -2, -2.5 and -.5, but not -2e-3.
fn looks_negative_number(t: &str) -> bool {
    let Some(rest) = t.strip_prefix('-') else { return false };
    let digits = |s: &str| s.bytes().all(|b| b.is_ascii_digit());
    match rest.split_once('.') {
        Some((whole, fraction)) => digits(whole) && !fraction.is_empty() && digits(fraction),
        None => !rest.is_empty() && digits(rest),
    }
}

impl Args {
    /// Parses as argparse does: `--flag value`, `--flag=value`, unique prefixes of a flag.
    /// The error text is argparse's (printed after its usage line, exit status 2).
    pub fn parse(specs: Vec<Spec>, argv: &[String]) -> Result<Args, String> {
        let mut vals: Vec<Val> = specs.iter().map(|sp| sp.default.clone()).collect();
        // argparse reports unknown tokens only after parsing the known options.
        let mut extras = Vec::new();
        let mut i = 0;
        while i < argv.len() {
            let a = &argv[i];
            if a == "--" {
                extras.extend_from_slice(&argv[i..]);
                break;
            }
            i += 1;
            if !a.starts_with("--") { extras.push(a.clone()); continue; }
            let (name, inline) = match a.split_once('=') { Some((n, v)) => (n, Some(v.to_string())), None => (a.as_str(), None) };
            let k = match specs.iter().position(|sp| sp.flag == name) {
                Some(k) => k,
                None => {
                    let c: Vec<usize> = specs.iter().enumerate().filter(|(_, sp)| sp.flag.starts_with(name)).map(|(k, _)| k).collect();
                    match c.len() {
                        1 => c[0],
                        0 => { extras.push(a.clone()); continue; }
                        _ => return Err(format!("ambiguous option: {name} could match {}", c.iter().map(|&k| specs[k].flag).collect::<Vec<_>>().join(", "))),
                    }
                }
            };
            if specs[k].kind == Flag {
                if inline.is_some() { return Err(format!("argument {}: ignored explicit argument '{}'", specs[k].flag, inline.unwrap())); }
                vals[k] = Val::Bool(true);
                continue;
            }
            let v = match inline {
                Some(v) => v,
                None => {
                    if i >= argv.len() || (argv[i].starts_with('-') && !looks_negative_number(&argv[i]) && argv[i] != "-") { return Err(format!("argument {}: expected one argument", specs[k].flag)); }
                    i += 1;
                    argv[i - 1].clone()
                }
            };
            vals[k] = match specs[k].kind {
                Str => Val::Str(v),
                Int => Val::Int(py_number(&v).ok_or_else(|| format!("argument {}: invalid int value: '{v}'", specs[k].flag))?),
                Float => Val::Float(py_number(&v).ok_or_else(|| format!("argument {}: invalid float value: '{v}'", specs[k].flag))?),
                Flag => unreachable!(),
            };
        }
        if !extras.is_empty() { return Err(format!("unrecognized arguments: {}", extras.join(" "))); }
        Ok(Args { specs, vals })
    }
    fn at(&self, flag: &str) -> &Val { &self.vals[self.specs.iter().position(|sp| sp.flag == flag).unwrap_or_else(|| panic!("no option {flag}"))] }
    pub fn str(&self, flag: &str) -> Option<&str> { match self.at(flag) { Val::Str(s) => Some(s), _ => None } }
    pub fn float(&self, flag: &str) -> Option<f64> { match self.at(flag) { Val::Float(f) => Some(*f), Val::Int(i) => Some(*i as f64), _ => None } }
    pub fn int(&self, flag: &str) -> Option<i64> { match self.at(flag) { Val::Int(i) => Some(*i), _ => None } }
    pub fn flag(&self, flag: &str) -> bool { matches!(self.at(flag), Val::Bool(true)) }
    pub fn set(&mut self, flag: &str, v: Val) { let k = self.specs.iter().position(|sp| sp.flag == flag).unwrap(); self.vals[k] = v; }
    /// Truthiness as Python's `if args.x:` (None, "", 0, 0.0, False are false).
    pub fn truthy(&self, flag: &str) -> bool {
        match self.at(flag) { Val::None => false, Val::Str(s) => !s.is_empty(), Val::Int(i) => *i != 0, Val::Float(f) => *f != 0.0, Val::Bool(b) => *b }
    }
    pub fn is_none(&self, flag: &str) -> bool { matches!(self.at(flag), Val::None) }

    /// The lines after "Call:" in the log: the options that differ from their defaults, in the
    /// order the original defines them, as the original's string operations leave them.
    pub fn call_header(&self, program: &str, masthead: &str) -> String {
        let mut header = String::from(masthead);
        header.push_str("Call: \n");
        header.push_str(&format!("./{program} \\\n"));
        let options: Vec<String> = self.specs.iter().zip(&self.vals).filter(|(sp, v)| **v != sp.default && !(v.is_nan_float() && sp.default.is_nan_float()))
            .map(|(sp, v)| format!("--{} {} \\", sp.flag[2..].replace('_', "-"), v.py_str())).collect();
        header.push_str(&options.join("\n").replace("True", "").replace("False", ""));
        // header[0:-1] + '\n'
        let mut chars: Vec<char> = header.chars().collect();
        chars.pop();
        let mut h: String = chars.into_iter().collect();
        h.push('\n');
        h
    }
}
impl Val { fn is_nan_float(&self) -> bool { false } }
