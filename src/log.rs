// SPDX-License-Identifier: GPL-3.0-or-later
// Part of ldsc_fast (https://github.com/fast-genetics/ldsc_fast). See LICENSE and THIRD_PARTY.md.
//! The log of the originals: every message goes to the log file and to standard output.
use std::io::Write;

pub struct Logger { file: Option<std::fs::File>, started: std::time::Instant }

impl Logger {
    pub fn new(path: &str) -> Result<Logger, String> {
        let f = std::fs::File::create(path).map_err(|e| format!("[Errno {}] {}: '{path}'", e.raw_os_error().unwrap_or(0), os_text(&e)))?;
        Ok(Logger { file: Some(f), started: std::time::Instant::now() })
    }
    pub fn log(&mut self, msg: &str) {
        if let Some(f) = self.file.as_mut() { let _ = writeln!(f, "{msg}"); }
        println!("{msg}");
    }
    pub fn seconds(&self) -> f64 { self.started.elapsed().as_secs_f64() }
}
/// Python's text for an operating-system error.
pub fn os_text(e: &std::io::Error) -> String {
    match e.kind() {
        std::io::ErrorKind::NotFound => "No such file or directory".into(),
        std::io::ErrorKind::PermissionDenied => "Permission denied".into(),
        _ => e.to_string(),
    }
}
/// `time.ctime()`: "Thu Dec  3 10:45:37 2026" in local time.
pub fn ctime() -> String { chrono::Local::now().format("%a %b %e %H:%M:%S %Y").to_string() }

/// `sec_to_str(round(t, 2))` of ldsc.py: days, hours and minutes when they are not zero, then
/// the seconds, each as Python prints a float.
pub fn sec_to_str(t: f64) -> String {
    let t = fast_numpy::text::py_round(t, 2);
    let divmod = |a: f64, b: f64| { let q = (a / b).floor(); (q, a - q * b) };
    let (m, s) = divmod(t, 60.0);
    let (h, m) = divmod(m, 60.0);
    let (d, h) = divmod(h, 24.0);
    let r = fast_numpy::text::repr_float;
    let mut f = String::new();
    if d > 0.0 { f.push_str(&format!("{}d:", r(d))); }
    if h > 0.0 { f.push_str(&format!("{}h:", r(h))); }
    if m > 0.0 { f.push_str(&format!("{}m:", r(m))); }
    f.push_str(&format!("{}s", r(s)));
    f
}

pub const VERSION_OF_ORIGINAL: &str = "3.0.1";
pub fn masthead() -> String {
    let mut m = String::from("*********************************************************************\n");
    m.push_str("* LD Score Regression (LDSC)\n");
    m.push_str(&format!("* Version {VERSION_OF_ORIGINAL}\n"));
    m.push_str("* (C) 2014-2019 Brendan Bulik-Sullivan and Hilary Finucane\n");
    m.push_str("* Broad Institute of MIT and Harvard / MIT Department of Mathematics\n");
    m.push_str("* GNU General Public License v3\n");
    m.push_str("*********************************************************************\n");
    m
}
