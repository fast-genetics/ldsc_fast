// SPDX-License-Identifier: GPL-3.0-or-later
//! Exit codes, last error lines and accepted values from CBIIT/ldsc 128f996
//! (ldsc.py in the Python 3.13 reference environment). No analysis is selected.
use std::process::{Command, Output};

fn run(args: &str, exact: bool) -> Output {
    let dir = std::env::temp_dir().join(format!("ldsc_fast_cli_{}_{}", std::process::id(), std::thread::current().name().unwrap()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_ldsc_fast"));
    if exact { cmd.arg("--exact"); }
    let output = cmd.args(args.split_whitespace()).current_dir(&dir).output().unwrap();
    std::fs::remove_dir_all(dir).unwrap();
    output
}

#[test]
fn only_unrecognized_tokens_are_reported() {
    for (args, extras) in [
        ("--bfile panel --l2 --unknown --out result", "--unknown"),
        ("extra --out test --other v --l2 tail", "extra --other v tail"),
        ("-- --out test", "-- --out test"),
    ] {
        for exact in [false, true] {
            let out = run(args, exact);
            assert_eq!(out.status.code(), Some(2), "{args}");
            assert_eq!(String::from_utf8(out.stderr).unwrap(), format!("ldsc.py: error: unrecognized arguments: {extras}\n"));
        }
    }
}

#[test]
fn bad_numeric_options_stop_before_analysis() {
    for (args, message) in [
        ("--n-blocks 1__2", "--n-blocks: invalid int value: '1__2'"),
        ("--n-blocks 12_", "--n-blocks: invalid int value: '12_'"),
        ("--maf ._2", "--maf: invalid float value: '._2'"),
        ("--unknown --maf ._1", "--maf: invalid float value: '._1'"),
        ("--maf -1e-3", "--maf: expected one argument"),
        ("--maf -1.", "--maf: expected one argument"),
        ("--maf -1_2", "--maf: expected one argument"),
        ("--maf=++inf", "--maf: invalid float value: '++inf'"),
    ] {
        for exact in [false, true] {
            let out = run(args, exact);
            assert_eq!(out.status.code(), Some(2), "{args}");
            assert_eq!(String::from_utf8(out.stderr).unwrap(), format!("ldsc.py: error: argument {message}\n"));
        }
    }
}

#[test]
fn valid_separators_decimals_and_inline_exponents_keep_their_values() {
    for (args, expected) in [
        ("--maf -.2", "--maf -0.2 "),
        ("--maf 0.1_2", "--maf 0.12 "),
        ("--maf=-1e-3 --n-blocks 1_2", "--maf -0.001 \\\n--n-blocks 12 "),
    ] {
        for exact in [false, true] {
            let out = run(args, exact);
            assert_eq!(out.status.code(), Some(0), "{args}");
            assert!(String::from_utf8(out.stdout).unwrap().contains(expected), "{args}");
        }
    }
}
