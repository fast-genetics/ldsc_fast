// SPDX-License-Identifier: GPL-3.0-or-later
// Part of ldsc_fast (https://github.com/fast-genetics/ldsc_fast). See LICENSE and THIRD_PARTY.md.
mod annot;
mod args;
mod jackknife;
mod l2;
mod ldscore;
mod log;
mod munge;
mod regress;
mod selftest;
mod show;
mod sumstats;
mod tbl;

use args::Args;

/// What a run ends with: the Python exception of the original (its class and message), which
/// decides the last lines of the log and the exit status.
pub type PyResult<T> = Result<T, String>;
/// `--exact`: the original with its errors. Without it the corrections of docs/LDSC_NOTES.md apply.
pub static EXACT: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
pub fn exact() -> bool { EXACT.load(std::sync::atomic::Ordering::Relaxed) }
/// An exception raised while another was being handled: both are in the traceback.
pub fn chain(first: &str, second: &str) -> String { format!("{first}\u{1}{second}") }
/// `traceback.format_exc()` as it is compared: the stack lines are not reproduced.
pub fn traceback(e: &str) -> String {
    e.split('\u{1}').map(|x| format!("Traceback (most recent call last):\n{x}\n")).collect::<Vec<_>>().join("\nDuring handling of the above exception, another exception occurred:\n\n")
}
/// `str(exception)` of the last exception of a chain.
pub fn message(e: &str) -> String {
    let last = e.rsplit('\u{1}').next().unwrap();
    last.split_once(": ").map(|(_, m)| m.to_string()).unwrap_or_else(|| last.to_string())
}

fn run_ldsc(argv: &[String]) -> i32 {
    let mut a = match Args::parse(args::ldsc_specs(), argv) { Ok(a) => a, Err(e) => { eprintln!("ldsc.py: error: {e}"); return 2; } };
    if a.str("--out") == Some("") { a.set("--out", args::Val::Str("ldsc".into())); }
    let out = a.str("--out").unwrap().to_string();
    let mut log = match log::Logger::new(&format!("{out}.log")) { Ok(l) => l, Err(e) => { eprintln!("FileNotFoundError: {e}"); return 1; } };
    let mut header_args = Args::parse(args::ldsc_specs(), argv).unwrap();
    if header_args.str("--out") == Some("") { header_args.set("--out", args::Val::Str("ldsc".into())); }
    let header = { let mut specs_default = args::ldsc_specs(); specs_default[0].default = args::Val::Str("ldsc".into()); Args { specs: specs_default, vals: header_args.vals.clone() }.call_header("ldsc.py", &log::masthead()) };
    log.log(&header);
    log.log(&format!("Beginning analysis at {}", log::ctime()));
    let result: PyResult<bool> = (|| {
        if a.int("--n-blocks").unwrap() <= 1 { return Err("ValueError: --n-blocks must be an integer > 1.".into()); }
        if !a.is_none("--bfile") {
            // `if args.l2 is None` of the original never holds (the default is False): no check here either
            if !a.is_none("--annot") && !a.is_none("--extract") { return Err("ValueError: --annot and --extract are currently incompatible.".into()); }
            if !a.is_none("--cts-bin") && !a.is_none("--extract") { return Err("ValueError: --cts-bin and --extract are currently incompatible.".into()); }
            if !a.is_none("--annot") && !a.is_none("--cts-bin") { return Err("ValueError: --annot and --cts-bin are currently incompatible.".into()); }
            if a.is_none("--cts-bin") != a.is_none("--cts-breaks") { return Err("ValueError: Must set both or neither of --cts-bin and --cts-breaks.".into()); }
            if a.flag("--per-allele") && !a.is_none("--pq-exp") { return Err("ValueError: Cannot set both --per-allele and --pq-exp (--per-allele is equivalent to --pq-exp 1).".into()); }
            if a.flag("--per-allele") { a.set("--pq-exp", args::Val::Int(1)); }
            l2::ldscore(&a, &mut log)?;
            return Ok(true);
        }
        let truthy: std::collections::HashSet<&str> = ["--h2", "--rg", "--h2-cts", "--ref-ld", "--ref-ld-chr", "--w-ld", "--w-ld-chr", "--frqfile", "--frqfile-chr"].into_iter().filter(|f| a.truthy(f)).collect();
        let any = |f: &str| truthy.contains(f);
        if (any("--h2") || any("--rg") || any("--h2-cts")) && (any("--ref-ld") || any("--ref-ld-chr")) && (any("--w-ld") || any("--w-ld-chr")) {
            if !a.is_none("--h2") && !a.is_none("--rg") { return Err("ValueError: Cannot set both --h2 and --rg.".into()); }
            if any("--ref-ld") && any("--ref-ld-chr") { return Err("ValueError: Cannot set both --ref-ld and --ref-ld-chr.".into()); }
            if any("--w-ld") && any("--w-ld-chr") { return Err("ValueError: Cannot set both --w-ld and --w-ld-chr.".into()); }
            if a.is_none("--samp-prev") != a.is_none("--pop-prev") { return Err("ValueError: Must set both or neither of --samp-prev and --pop-prev.".into()); }
            if !a.flag("--overlap-annot") || a.flag("--not-M-5-50") {
                if !a.is_none("--frqfile") || !a.is_none("--frqfile-chr") {
                    log.log("The frequency file is unnecessary and is being ignored.");
                    a.set("--frqfile", args::Val::None); a.set("--frqfile-chr", args::Val::None);
                }
            }
            if a.flag("--overlap-annot") && !a.flag("--not-M-5-50") && !((any("--frqfile") && any("--ref-ld")) || (any("--frqfile-chr") && any("--ref-ld-chr"))) {
                return Err("ValueError: Must set either --frqfile and --ref-ld or --frqfile-chr and --ref-ld-chr".into());
            }
            if any("--rg") { sumstats::estimate_rg(&a, &mut log)?; } else if any("--h2") { sumstats::estimate_h2(&a, &mut log)?; } else { sumstats::cell_type_specific(&a, &mut log)?; }
            return Ok(true);
        }
        Ok(false)
    })();
    let status = match result {
        Ok(true) => 0,
        Ok(false) => { println!("{header}"); println!("Error: no analysis selected."); println!("ldsc.py -h describes options."); 0 }
        Err(e) => {
            println!("############ {}", message(&e));
            log.log(&traceback(&e));
            1
        }
    };
    log.log(&format!("Analysis finished at {}", log::ctime()));
    let t = log.seconds();
    log.log(&format!("Total time elapsed: {}", log::sec_to_str(t)));
    status
}

fn main() {
    let mut argv: Vec<String> = std::env::args().skip(1).collect();
    if argv.iter().any(|x| x == "--exact") { EXACT.store(true, std::sync::atomic::Ordering::Relaxed); argv.retain(|x| x != "--exact"); }
    let status = match argv.first().map(|s| s.as_str()) {
        Some("version") | Some("--version") => { println!("ldsc_fast {}", env!("CARGO_PKG_VERSION")); 0 }
        Some("selftest") => selftest::run(),
        Some("munge-sumstats") => match Args::parse(args::munge_specs(), &argv[1..]) {
            Err(e) => { eprintln!("munge_sumstats.py: error: {e}"); 2 }
            Ok(a) => munge::run(&a),
        },
        Some("make-annot") => match Args::parse(args::annot_specs(), &argv[1..]) {
            Err(e) => { eprintln!("make_annot.py: error: {e}"); 2 }
            Ok(a) => match annot::run(&a) { Ok(()) => 0, Err(e) => { eprintln!("{}", traceback(&e)); 1 } },
        },
        _ => run_ldsc(&argv),
    };
    std::process::exit(status);
}
