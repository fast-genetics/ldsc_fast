// SPDX-License-Identifier: GPL-3.0-or-later
// Part of ldsc_fast (https://github.com/fast-genetics/ldsc_fast). See LICENSE and THIRD_PARTY.md.
//! p-values below the smallest double (docs/LDSC_NOTES.md). `tests/tiny_p/expected.sumstats` is
//! what the original writes with the same correction (validation/public/patch_tiny_p.py), which
//! finds |Z| with scipy; `--exact` removes these SNPs as the unchanged original does.
use std::io::Read;
use std::process::Command;

fn munge(exact: bool, tag: &str) -> (String, String) {
    let dir = std::env::temp_dir().join(format!("ldsc_fast_tiny_p_{}_{tag}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let out = dir.join("out");
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_ldsc_fast"));
    cmd.arg("munge-sumstats");
    if exact { cmd.arg("--exact"); }
    cmd.args(["--sumstats", concat!(env!("CARGO_MANIFEST_DIR"), "/tests/tiny_p/in.txt"), "--out", out.to_str().unwrap()]);
    assert!(cmd.output().unwrap().status.success());
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(dir.join("out.sumstats.gz")).unwrap()).read_to_string(&mut text).unwrap();
    let log = std::fs::read_to_string(dir.join("out.log")).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    (text, log)
}

#[test]
fn default_mode_reads_them_from_their_text() {
    let (text, log) = munge(false, "default");
    assert_eq!(text, include_str!("tiny_p/expected.sumstats"));
    assert!(log.contains("Removed 2 SNPs with out-of-bounds p-values."));
    assert!(log.contains("Read 3 p-values below the smallest double (4.9e-324) from their text"));
}

#[test]
fn exact_mode_removes_them() {
    let (text, log) = munge(true, "exact");
    let snps: Vec<&str> = text.lines().skip(1).map(|l| l.split('\t').next().unwrap()).collect();
    assert_eq!(snps, ["rs1", "rs2", "rs6", "rs9"]);
    assert!(log.contains("Removed 5 SNPs with out-of-bounds p-values."));
}
