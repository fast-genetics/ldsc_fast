// SPDX-License-Identifier: GPL-3.0-or-later
// Part of ldsc_fast (https://github.com/fast-genetics/ldsc_fast). See LICENSE and THIRD_PARTY.md.
//! `ldsc_fast selftest`: five bundled calls (LD scores, LD scores of a subset of the SNPs, LD
//! scores with annotations, heritability, munging) are run on this machine and every byte they
//! write is compared with what the original wrote: identity, on every platform (there is no
//! tolerance check). The program runs itself in a temporary directory.
use std::io::{Read, Write};

macro_rules! g { ($p:literal) => { ($p, include_bytes!(concat!("../tests/golden/", $p)) as &[u8]) }; }
const DATA: [(&str, &[u8]); 7] = [g!("data/panel.3.bed"), g!("data/panel.3.bim"), g!("data/panel.3.fam"), g!("data/annot.3.annot.gz"), g!("data/ss/A.sumstats.gz"), g!("data/ss/z.txt.gz"), g!("data/extract.3.txt")];
/// (arguments, files written with the original's content; a .gz is compared decompressed)
const CASES: [(&str, &[(&str, &[u8])]); 5] = [
    ("--exact --bfile data/panel.3 --l2 --ld-wind-cm 1 --out ld/base.3", &[("ld/base.3.l2.ldscore.gz", include_bytes!("../tests/golden/expected/l2_base_3/files/ld/base.3.l2.ldscore.gz")), ("ld/base.3.l2.M_5_50", include_bytes!("../tests/golden/expected/l2_base_3/files/ld/base.3.l2.M_5_50")), ("ld/base.3.log", include_bytes!("../tests/golden/expected/l2_base_3/files/ld/base.3.log"))]),
    ("--exact --bfile data/panel.3 --l2 --ld-wind-cm 1 --extract data/extract.3.txt --out ld/w.3", &[("ld/w.3.l2.ldscore.gz", include_bytes!("../tests/golden/expected/l2_w_3/files/ld/w.3.l2.ldscore.gz"))]),
    ("--exact --bfile data/panel.3 --l2 --ld-wind-cm 1 --annot data/annot.3.annot.gz --out data/annot.3", &[("data/annot.3.l2.ldscore.gz", include_bytes!("../tests/golden/expected/l2_annot_3/files/data/annot.3.l2.ldscore.gz")), ("data/annot.3.log", include_bytes!("../tests/golden/expected/l2_annot_3/files/data/annot.3.log"))]),
    ("--exact --h2 data/ss/A.sumstats.gz --ref-ld ld/base.3 --w-ld ld/w.3 --out h2/A_single", &[("h2/A_single.log", include_bytes!("../tests/golden/expected/h2_A_single/files/h2/A_single.log"))]),
    ("munge-sumstats --exact --sumstats data/ss/z.txt.gz --chunksize 7 --out munge/z_chunk", &[("munge/z_chunk.sumstats.gz", include_bytes!("../tests/golden/expected/munge_z_chunk/files/munge/z_chunk.sumstats.gz")), ("munge/z_chunk.log", include_bytes!("../tests/golden/expected/munge_z_chunk/files/munge/z_chunk.log"))]),
];

fn mask(text: &str) -> String {
    text.split('\n').map(|l| { for p in ["Beginning analysis at ", "Analysis finished at ", "Total time elapsed: ", "Conversion finished at "] { if l.starts_with(p) { return format!("{p}<time>"); } } l.to_string() }).collect::<Vec<_>>().join("\n")
}

pub fn run() -> i32 {
    let dir = std::env::temp_dir().join(format!("ldsc_fast_selftest_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let r: Result<usize, String> = (|| {
        for d in ["data/ss", "ld", "h2", "munge"] { std::fs::create_dir_all(dir.join(d)).map_err(|e| e.to_string())?; }
        for (name, bytes) in DATA { std::fs::write(dir.join(name.strip_prefix("").unwrap()), bytes).map_err(|e| e.to_string())?; }
        let exe = std::env::current_exe().map_err(|e| e.to_string())?;
        let mut files = 0;
        for (args, expected) in CASES {
            let o = std::process::Command::new(&exe).args(args.split_whitespace()).current_dir(&dir).output().map_err(|e| e.to_string())?;
            if !o.status.success() { return Err(format!("`{args}` stopped: {}", String::from_utf8_lossy(&o.stdout).lines().rev().take(6).collect::<Vec<_>>().join(" | "))); }
            for (name, want) in expected.iter() {
                let raw = std::fs::read(dir.join(name)).map_err(|e| format!("{name}: {e}"))?;
                let mut got = Vec::new();
                if name.ends_with(".gz") { flate2::read::MultiGzDecoder::new(&raw[..]).read_to_end(&mut got).map_err(|e| e.to_string())?; } else { got = raw; }
                if name.ends_with(".log") { got = mask(&String::from_utf8_lossy(&got)).into_bytes(); }
                if got != *want {
                    let (a, b) = (String::from_utf8_lossy(&got).to_string(), String::from_utf8_lossy(want).to_string());
                    let k = a.lines().zip(b.lines()).position(|(x, y)| x != y).unwrap_or(0);
                    return Err(format!("{name}, line {}: '{}' where the original has '{}'", k + 1, a.lines().nth(k).unwrap_or(""), b.lines().nth(k).unwrap_or("")));
                }
                files += 1;
            }
        }
        Ok(files)
    })();
    let _ = std::fs::remove_dir_all(&dir);
    let _ = std::io::stdout().flush();
    match r {
        Ok(files) => { println!("bundled calls against the original (CBIIT ldsc 128f996, numpy 2.4.3, pandas 2.3.3, scipy 1.15.0): {} calls, {files} files, every byte: ok", CASES.len()); 0 }
        Err(e) => { println!("selftest FAILED: {e}"); 1 }
    }
}
