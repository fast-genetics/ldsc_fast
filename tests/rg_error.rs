// SPDX-License-Identifier: GPL-3.0-or-later
// Part of ldsc_fast (https://github.com/fast-genetics/ldsc_fast). See LICENSE and THIRD_PARTY.md.
//! A pair of traits whose regression weights turn negative: numpy stops on the square root
//! (`FloatingPointError: invalid value encountered in sqrt`), the original writes the error to
//! the log, gives NA for the pair and goes on with the next one. `tests/rg_error/expected.log`
//! is the log of the original (CBIIT ldsc 128f996) on this synthetic input, with the times
//! masked and the stack lines of the traceback left out (ldsc_fast prints the first and the
//! last line of a traceback). Version 0.1.1 stopped with a panic here.
use std::path::Path;
use std::process::Command;

fn copy_tree(from: &Path, to: &Path) {
    std::fs::create_dir_all(to).unwrap();
    for e in std::fs::read_dir(from).unwrap().flatten() { let (p, t) = (e.path(), to.join(e.file_name())); if p.is_dir() { copy_tree(&p, &t); } else { std::fs::copy(&p, &t).unwrap(); } }
}

#[test]
fn negative_weights_give_the_error_of_the_original() {
    let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/rg_error");
    let work = std::env::temp_dir().join(format!("ldsc_fast_rg_error_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&work);
    copy_tree(&src, &work);
    let out = Command::new(env!("CARGO_BIN_EXE_ldsc_fast")).current_dir(&work)
        .args(["--exact", "--rg", "a.sumstats.gz,b.sumstats.gz,c.sumstats.gz", "--ref-ld-chr", "ld/chr", "--w-ld-chr", "w/chr", "--out", "X"]).output().unwrap();
    assert!(out.status.success(), "ldsc_fast stopped: {}", String::from_utf8_lossy(&out.stderr));
    let log = std::fs::read_to_string(work.join("X.log")).unwrap();
    let _ = std::fs::remove_dir_all(&work);
    let masked: Vec<String> = log.split('\n').map(|l| {
        for p in ["Beginning analysis at ", "Analysis finished at ", "Total time elapsed: "] { if l.starts_with(p) { return format!("{p}<time>"); } }
        l.to_string()
    }).collect();
    let expected = include_str!("rg_error/expected.log");
    assert!(expected.contains("FloatingPointError: invalid value encountered in sqrt"));
    assert_eq!(masked.join("\n"), expected);
}
