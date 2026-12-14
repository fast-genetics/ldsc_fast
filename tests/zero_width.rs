// SPDX-License-Identifier: GPL-3.0-or-later
// Part of ldsc_fast (https://github.com/fast-genetics/ldsc_fast). See LICENSE and THIRD_PARTY.md.
//! `make-annot --bed-file` with zero-width records (start == end, insertions in UCSC
//! coordinates). `tests/zero_width/cases.tsv` holds what the original writes (make_annot.py with
//! bedtools 2.31.1, made by `validation/golden/make_zero_width.py`): 29 hand-made cases and 1,500
//! random ones (seed 1). In both modes the port gives the same annotation, or stops where the
//! original stops (a zero-width record at position 0). Synthetic data only.
use std::process::Command;

#[test]
fn zero_width_records_as_the_original() {
    let dir = std::env::temp_dir().join(format!("ldsc_fast_zero_width_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let root = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/zero_width/");
    let mut n = 0;
    for line in std::fs::read_to_string(format!("{root}cases.tsv")).unwrap().lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let (id, bim, nomerge, recs, expected) = (f[0], f[1], f[2] == "1", f[3], f[4]);
        let bed = dir.join("c.txt");
        let text: String = recs.split(';').map(|r| { let p: Vec<&str> = r.split(':').collect(); format!("{}\t{}\t{}\n", p[0], p[1], p[2]) }).collect();
        std::fs::write(&bed, text).unwrap();
        for exact in [false, true] {
            let out = dir.join("o.annot");
            let _ = std::fs::remove_file(&out);
            let mut cmd = Command::new(env!("CARGO_BIN_EXE_ldsc_fast"));
            cmd.arg("make-annot");
            if exact { cmd.arg("--exact"); }
            if nomerge { cmd.arg("--nomerge"); }
            cmd.args(["--bed-file", bed.to_str().unwrap(), "--bimfile", &format!("{root}{bim}"), "--annot-file", out.to_str().unwrap()]);
            let r = cmd.output().unwrap();
            if expected == "ERR" {
                assert!(!r.status.success(), "{id} (exact={exact}): the original stops, the port did not");
                let err = String::from_utf8_lossy(&r.stdout).to_string() + &String::from_utf8_lossy(&r.stderr);
                assert!(err.contains("zero-width record at position 0") && err.contains("c.txt"), "{id}: message: {err}");
            } else {
                assert!(r.status.success(), "{id} (exact={exact}): {}", String::from_utf8_lossy(&r.stderr));
                let got: String = std::fs::read_to_string(&out).unwrap().split_whitespace().skip(1).collect();
                assert_eq!(got, expected, "{id} (exact={exact}) {recs}");
            }
        }
        n += 1;
    }
    assert_eq!(n, 1529);
    let _ = std::fs::remove_dir_all(&dir);
}
