// The bundled answer key: every call of tests/golden/calls.tsv is run with ldsc_fast in a work
// directory, and its standard output, exit status and every file it writes are compared with
// what the original wrote (tests/golden/expected). Calls of the original are compared in exact
// mode; the calls named fixed_* are those of the original with its corrected lines
// (validation/golden/make_golden.py) and are compared in the default mode. Later calls read
// the original's files, whatever the port wrote, so that one difference is reported once.
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

fn mask(text: &str) -> String {
    let mut out: Vec<String> = Vec::new();
    let mut skip = false;
    for line in text.split('\n') {
        let mut l = line.to_string();
        for p in ["Beginning analysis at ", "Analysis finished at ", "Total time elapsed: ", "Conversion finished at "] { if line.starts_with(p) { l = format!("{p}<time>"); } }
        if line.starts_with("Traceback (most recent call last):") { skip = true; out.push(l); continue; }
        if skip && (line.starts_with(' ') || line.is_empty()) { continue; }
        skip = false;
        out.push(l);
    }
    out.join("\n")
}
fn content(path: &Path) -> Vec<u8> {
    let raw = std::fs::read(path).unwrap();
    let name = path.to_string_lossy();
    let mut out = Vec::new();
    if name.ends_with(".gz") { flate2::read::MultiGzDecoder::new(&raw[..]).read_to_end(&mut out).unwrap(); }
    else if name.ends_with(".bz2") { bzip2::read::MultiBzDecoder::new(&raw[..]).read_to_end(&mut out).unwrap(); }
    else { out = raw; }
    if name.ends_with(".log") { out = mask(&String::from_utf8_lossy(&out)).into_bytes(); }
    out
}
fn files_below(dir: &Path, base: &Path, out: &mut Vec<PathBuf>) {
    for entry in std::fs::read_dir(dir).unwrap() {
        let p = entry.unwrap().path();
        if p.is_dir() { files_below(&p, base, out); }
        else { out.push(p.strip_prefix(base).unwrap().to_path_buf()); }
    }
}
fn copy_tree(from: &Path, to: &Path) {
    std::fs::create_dir_all(to).unwrap();
    for e in std::fs::read_dir(from).unwrap().flatten() { let (p, t) = (e.path(), to.join(e.file_name())); if p.is_dir() { copy_tree(&p, &t); } else { std::fs::copy(&p, &t).unwrap(); } }
}

#[test]
fn answer_key() { run_key("exact", &[], None, true); }

/// The LD kernels have a path with vector instructions and a portable one beside it. No
/// workflow runs on a machine without AVX2, so the portable path is run here behind its
/// switch: the LD score calls of the key, in exact mode, must give the original's bytes.
#[test]
fn answer_key_portable_path() { run_key("portable", &[("LDSC_FAST_NO_AVX2", "1")], Some("l2"), true); }

/// The default mode computes LD from genotype counts, by lookup tables (with vector
/// instructions or without) or pair by pair. On the LD score calls of the key the three
/// must write what the exact mode writes: the original's bytes.
#[test]
fn answer_key_default_mode_ld() {
    run_key("default", &[], Some("l2"), false);
    run_key("default_portable", &[("LDSC_FAST_NO_AVX2", "1")], Some("l2"), false);
    run_key("default_pairwise", &[("LDSC_FAST_PLAIN", "1")], Some("l2"), false);
}

fn run_key(tag: &str, envs: &[(&str, &str)], prefix: Option<&str>, exact: bool) {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/golden");
    let work = std::env::temp_dir().join(format!("ldsc_fast_golden_{}_{tag}", std::process::id()));
    let _ = std::fs::remove_dir_all(&work);
    copy_tree(&root.join("data"), &work.join("data"));
    for d in ["ld", "h2", "rg", "cts", "munge", "annot", "err"] { std::fs::create_dir_all(work.join(d)).unwrap(); }
    let only = std::env::var("LDSC_FAST_ONLY").ok();
    let (mut n, mut bad) = (0, Vec::new());
    // Match each call against the inventory recorded when the original ran. An
    // error before opening a log (munge_err_no_out) legitimately writes no files.
    let inventory = std::fs::read_to_string(root.join("outputs.tsv")).unwrap();
    assert!(!inventory.is_empty(), "empty output inventory");
    let mut rows = inventory.lines();
    for line in std::fs::read_to_string(root.join("calls.tsv")).unwrap().lines().skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        let (name, prog, args, status) = (f[0], f[1], f[2], f[3].parse::<i32>().unwrap());
        let exp = root.join("expected").join(name);
        let mut row = rows.next().expect("missing output inventory row").split('\t');
        assert_eq!(row.next(), Some(name), "calls.tsv and outputs.tsv disagree");
        assert!(exp.join("stdout.txt").is_file(), "{name}: missing expected stdout");
        let expected_files: Vec<PathBuf> = row.map(PathBuf::from).collect();
        let files = exp.join("files");
        let mut found = Vec::new();
        if files.try_exists().unwrap() { files_below(&files, &files, &mut found); }
        found.sort();
        assert_eq!(found, expected_files, "{name}: incomplete or stale answer key");
        if only.as_ref().map(|o| name.starts_with(o.as_str())).unwrap_or(true) && prefix.map(|p| name.starts_with(p)).unwrap_or(true) {
            let mut cmd = Command::new(env!("CARGO_BIN_EXE_ldsc_fast"));
            match prog { "munge_sumstats" | "munge_sumstats_fixed" => { cmd.arg("munge-sumstats"); } "make_annot" => { cmd.arg("make-annot"); } _ => {} }
            if exact && !prog.ends_with("_fixed") { cmd.arg("--exact"); }
            let o = cmd.args(args.split_whitespace()).envs(envs.iter().copied()).current_dir(&work).output().unwrap();
            n += 1;
            let mut diffs: Vec<String> = Vec::new();
            if o.status.code() != Some(status) { diffs.push(format!("exit status {:?}, the original's {status}", o.status.code())); }
            if mask(&String::from_utf8_lossy(&o.stdout)) != std::fs::read_to_string(exp.join("stdout.txt")).unwrap() { diffs.push("standard output".into()); }
            for rel in &expected_files {
                let mine = work.join(rel);
                if !mine.exists() { diffs.push(format!("{}: not written", rel.display())); continue; }
                let (a, b) = (content(&mine), std::fs::read(exp.join("files").join(rel)).unwrap());
                if a != b {
                    let (al, bl): (Vec<&[u8]>, Vec<&[u8]>) = (a.split(|&c| c == b'\n').collect(), b.split(|&c| c == b'\n').collect());
                    let k = al.iter().zip(&bl).position(|(x, y)| x != y).unwrap_or(al.len().min(bl.len()));
                    let show = |v: &Vec<&[u8]>| v.get(k).map(|l| String::from_utf8_lossy(&l[..l.len().min(120)]).to_string()).unwrap_or_else(|| "<end>".into());
                    diffs.push(format!("{}: line {}: '{}' against '{}'", rel.display(), k + 1, show(&al), show(&bl)));
                }
            }
            if !diffs.is_empty() { bad.push((name.to_string(), diffs)); }
        }
        for rel in &expected_files {
            let dst = work.join(rel);
            std::fs::create_dir_all(dst.parent().unwrap()).unwrap();
            let raw = std::fs::read(exp.join("files").join(rel)).unwrap();
            let name = rel.to_string_lossy();
            if name.ends_with(".gz") { let mut g = flate2::write::GzEncoder::new(std::fs::File::create(&dst).unwrap(), flate2::Compression::fast()); g.write_all(&raw).unwrap(); g.finish().unwrap(); }
            else if name.ends_with(".bz2") { let mut g = bzip2::write::BzEncoder::new(std::fs::File::create(&dst).unwrap(), bzip2::Compression::fast()); g.write_all(&raw).unwrap(); g.finish().unwrap(); }
            else { std::fs::write(&dst, raw).unwrap(); }
        }
    }
    let _ = std::fs::remove_dir_all(&work);
    assert!(rows.next().is_none(), "calls.tsv is missing calls from outputs.tsv");
    for (name, diffs) in bad.iter().take(30) { eprintln!("DIFFERENT {name}"); for d in diffs.iter().take(4) { eprintln!("    {d}"); } }
    eprintln!("answer key ({tag}): {n} calls, {} identical, {} different", n - bad.len(), bad.len());
    assert!(bad.is_empty(), "{tag}: {} of {n} calls differ from the original", bad.len());
}
