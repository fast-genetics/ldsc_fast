#!/usr/bin/env python3
"""The bundled answer key of ldsc_fast: runs the original (CBIIT/ldsc, the reference
installation of the container) on synthetic data and stores everything it writes.

  apptainer exec --bind $PWD ldsc_original.sif /opt/ref/bin/python validation/golden/make_golden.py tests/golden

In tests/golden:
  data/                  the synthetic input (make_data.py, and the summary statistics simulated here)
  calls.tsv              name, program, arguments, exit status of the original
  outputs.tsv            one row per call, its name followed by the output paths in order
  expected/<name>/       stdout.txt, and every file the call wrote, at its path below the work
                         directory; a .gz or .bz2 file is stored decompressed under the same name
The calls run in one work directory in the order of calls.tsv, later calls reading what earlier
ones wrote, as a user chains them. Lines that hold a time are masked, and a Python traceback
is cut down to its last line (see `mask`)."""
import bz2, gzip, os, re, shutil, subprocess, sys
import numpy as np, pandas as pd
from scipy.stats import norm

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.abspath(sys.argv[1])
work = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else "/dev/shm/ldsc_golden_work"
PROG = {"ldsc": "/usr/local/bin/ldsc", "munge_sumstats": "/usr/local/bin/munge_sumstats", "make_annot": "/usr/local/bin/make_annot"}
TIME = re.compile(r"^(Beginning analysis at |Analysis finished at |Total time elapsed: |Conversion finished at ).*$", re.M)

def mask(text):
    text = TIME.sub(lambda m: m.group(1) + "<time>", text)
    out, skip = [], False
    for line in text.split("\n"):
        if line.startswith("Traceback (most recent call last):"): skip = True; out.append("Traceback (most recent call last):"); continue
        if skip and (line.startswith(" ") or line == ""): continue
        skip = False; out.append(line)
    return "\n".join(out)

def tree(d):
    r = {}
    for base, _, files in os.walk(d):
        for f in files:
            p = os.path.join(base, f); st = os.stat(p); r[os.path.relpath(p, d)] = (st.st_mtime_ns, st.st_size)
    return r

calls = []
def call(name, prog, args):
    calls.append((name, prog, args))

def run_all(start):
    for name, prog, args in calls[start:]:
        before = tree(work)
        env = dict(os.environ, NPY_DISABLE_CPU_FEATURES="AVX512F AVX512CD AVX512_SKX AVX512_CLX AVX512_CNL AVX512_ICL AVX512_SPR", OMP_NUM_THREADS="1", COLUMNS="80")
        p = subprocess.run([PROG[prog]] + args.split(), cwd=work, capture_output=True, text=True, env=env)
        exp = os.path.join(root, "expected", name); os.makedirs(exp, exist_ok=True)
        with open(os.path.join(exp, "stdout.txt"), "w") as f: f.write(mask(p.stdout))
        after = tree(work)
        outputs = [name]
        for rel, sig in sorted(after.items()):
            if before.get(rel) == sig: continue
            src = os.path.join(work, rel); dst = os.path.join(exp, "files", rel); os.makedirs(os.path.dirname(dst), exist_ok=True)
            raw = open(src, "rb").read()
            if rel.endswith(".gz"): raw = gzip.decompress(raw)
            elif rel.endswith(".bz2"): raw = bz2.decompress(raw)
            if rel.endswith(".log"): raw = mask(raw.decode()).encode()
            with open(dst, "wb") as f: f.write(raw)
            outputs.append(rel)
        inventory.append(outputs)
        status.append((name, prog, args, p.returncode))
        print(f"{name}\t{p.returncode}", flush=True)

status = []
inventory = []
if os.path.exists(work): shutil.move(work, work + ".old." + str(os.getpid()))
os.makedirs(work)
data = os.path.join(root, "data")
subprocess.run([sys.executable, os.path.join(here, "make_data.py"), data], check=True)
shutil.copytree(data, os.path.join(work, "data"))
for d in ("ld", "h2", "rg", "cts", "munge", "annot", "ss", "err"): os.makedirs(os.path.join(work, d))

# ---------------------------------------------------------------- LD scores
L = "ldsc"
for c in (1, 2, 3):
    call(f"l2_base_{c}", L, f"--bfile data/panel.{c} --l2 --ld-wind-cm 1 --out ld/base.{c}")
    call(f"l2_w_{c}", L, f"--bfile data/panel.{c} --l2 --ld-wind-cm 1 --extract data/extract.{c}.txt --out ld/w.{c}")
    call(f"l2_annot_{c}", L, f"--bfile data/panel.{c} --l2 --ld-wind-cm 1 --annot data/annot.{c}.annot.gz --out data/annot.{c}")      # beside the .annot files, where --overlap-annot looks for them
    call(f"l2_bins_{c}", L, f"--bfile data/panel.{c} --l2 --ld-wind-cm 1 --cts-bin data/cont.{c}.cts,data/cont2.{c}.cts --cts-breaks N0.5,0.5x2.5,5,7.5 --out ld/bins.{c}")
    for k in (0, 1):
        call(f"l2_cell{k}_{c}", L, f"--bfile data/panel.{c} --l2 --ld-wind-cm 1 --annot data/cell{k}.{c}.annot.gz --out data/cell{k}.{c}")
B = "--bfile data/panel.3 --l2"
for name, a in [
    ("kb", "--ld-wind-kb 200"), ("kb_small", "--ld-wind-kb 3"), ("snps", "--ld-wind-snps 50"), ("snps_chunk3", "--ld-wind-snps 7 --chunk-size 3"),
    ("snps_chunk1", "--ld-wind-snps 20 --chunk-size 1"), ("chunk_big", "--ld-wind-cm 0.5 --chunk-size 1000"), ("chunk_17", "--ld-wind-cm 0.5 --chunk-size 17"),
    ("cm_small", "--ld-wind-cm 0.01"), ("maf", "--ld-wind-cm 1 --maf 0.05"), ("maf_high", "--ld-wind-cm 1 --maf 0.3"), ("keep", "--ld-wind-cm 1 --keep data/keep.txt"),
    ("keep_extract_maf", "--ld-wind-kb 100 --keep data/keep.txt --extract data/extract.3.txt --maf 0.1"),
    ("thin", "--ld-wind-cm 1 --annot data/thin.3.annot --thin-annot"), ("pq", "--ld-wind-cm 1 --pq-exp 0.5"), ("pq_neg", "--ld-wind-cm 1 --pq-exp -1"),
    ("per_allele", "--ld-wind-cm 1 --per-allele"), ("pq_annot", "--ld-wind-cm 1 --pq-exp 1 --annot data/annot.3.annot.gz"),
    ("print_snps", "--ld-wind-cm 1 --print-snps data/print.3.txt"), ("annot_print_snps", "--ld-wind-cm 1 --annot data/annot.3.annot.gz --print-snps data/print.3.txt"),
    ("cts", "--ld-wind-cm 1 --cts-bin data/cont.3.cts --cts-breaks 0"), ("cts_breaks", "--ld-wind-cm 1 --cts-bin data/cont.3.cts --cts-breaks N1,0,0.5"),
    ("cts_two", "--ld-wind-cm 1 --cts-bin data/cont.3.cts,data/cont2.3.cts --cts-breaks N1,0,1x2,5 --cts-names a,b"),
    ("cts_noprint", "--ld-wind-cm 1 --cts-bin data/cont2.3.cts --cts-breaks 3,6 --no-print-annot"),
    ("whole_chr", "--ld-wind-cm 100 --yes-really"), ("whole_chr_annot", "--ld-wind-kb 100000 --yes-really --annot data/annot.3.annot.gz --chunk-size 64"),
    ("annot_maf_keep", "--ld-wind-cm 1 --annot data/annot.3.annot.gz --maf 0.1 --keep data/keep.txt"),
    # the original stops
    ("err_whole_chr", "--ld-wind-cm 100"), ("err_two_winds", "--ld-wind-cm 1 --ld-wind-kb 100"), ("err_no_wind", ""), ("err_annot_extract", "--ld-wind-cm 1 --annot data/annot.3.annot.gz --extract data/extract.3.txt"),
    ("err_annot_other_chr", "--ld-wind-cm 1 --annot data/annot.2.annot.gz"), ("err_cts_outside", "--ld-wind-cm 1 --cts-bin data/cont.3.cts --cts-breaks 100"),
    ("err_cts_no_breaks", "--ld-wind-cm 1 --cts-bin data/cont.3.cts"), ("err_per_allele_pq", "--ld-wind-cm 1 --per-allele --pq-exp 1"),
    ("err_maf_all", "--ld-wind-cm 1 --maf 0.6"), ("err_n_blocks", "--ld-wind-cm 1 --n-blocks 1"), ("err_keep_none", "--ld-wind-cm 1 --keep data/extract.3.txt"),
]:
    call(f"l2v_{name}", L, f"{B} {a} --out ld/v_{name}")
call("l2v_err_no_l2", L, "--bfile data/panel.3 --ld-wind-cm 1 --out ld/v_err_no_l2")
call("l2v_err_no_file", L, "--bfile data/nothing --l2 --ld-wind-cm 1 --out ld/v_err_no_file")
call("err_nothing", L, "--out err/nothing")
run_all(0)

# ---------------------------------------------------------------- summary statistics, simulated on the original's LD scores
def simulate():
    rng = np.random.default_rng(42)
    bim = pd.concat([pd.read_csv(os.path.join(data, f"panel.{c}.bim"), sep="\t", header=None, names=["CHR", "SNP", "CM", "BP", "A1", "A2"]) for c in (1, 2, 3)], ignore_index=True)
    ld = pd.concat([pd.read_csv(os.path.join(work, f"ld/base.{c}.l2.ldscore.gz"), sep="\t") for c in (1, 2, 3)], ignore_index=True)
    d = bim.merge(ld[["SNP", "L2"]], on="SNP", how="left"); d["L2"] = d["L2"].fillna(1.0)
    m = len(d); M = float(len(ld)); comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    e = rng.normal(size=(m, 4)); e[:, 1] = 0.6 * e[:, 0] + 0.8 * e[:, 1]; e[:, 2] = -0.4 * e[:, 0] + 0.9165 * e[:, 2]
    spec = {"A": (0.5, 900.0, 0), "B": (0.35, 700.0, 1), "C": (0.25, 1200.0, 2), "null": (0.0, 500.0, 3), "big": (0.9, 60000.0, 0), "amb": (0.5, 900.0, 0), "mis": (0.35, 700.0, 1)}
    ambiguous = np.array([comp[x] == y for x, y in zip(d["A1"], d["A2"])])
    ssd = os.path.join(data, "ss"); os.makedirs(ssd, exist_ok=True)
    for t, (h2, n, k) in spec.items():
        nn = np.round(n * rng.uniform(0.85, 1.0, m), 3 if t == "B" else 0)
        z = np.sqrt(1.0 + nn * h2 * d["L2"].values / M) * e[:, k]
        a1, a2 = d["A1"].values.copy(), d["A2"].values.copy()
        if t in ("B", "C", "mis"):                                   # other reference alleles, the other strand; in "mis" a few that do not match
            flip = rng.random(m) < 0.3; a1[flip], a2[flip] = d["A2"].values[flip], d["A1"].values[flip]; z = np.where(flip, -z, z)
            strand = rng.random(m) < 0.2; a1 = np.where(strand, [comp[x] for x in a1], a1); a2 = np.where(strand, [comp[x] for x in a2], a2)
            bad = (rng.random(m) < 0.01) & (t == "mis"); a1 = np.where(bad, "A", a1); a2 = np.where(bad, "C", a2)
        x = pd.DataFrame({"SNP": d["SNP"], "A1": a1, "A2": a2, "Z": z, "N": nn})
        keep = rng.random(m) < (0.93 if t != "big" else 0.99)
        if t != "amb": keep &= ~ambiguous                             # munge_sumstats removes strand-ambiguous SNPs; "amb" keeps them
        x = x[keep]
        if t == "A": x = pd.concat([x, x.iloc[[3, 10]]], ignore_index=True)       # two duplicated names
        if t == "C": x.loc[x.index[::40], "Z"] = np.nan                           # missing statistics
        x.to_csv(os.path.join(ssd, f"{t}.sumstats.gz"), sep="\t", index=False, float_format="%.3f", na_rep="", compression="gzip")
        # the same trait as a GWAS would publish it, for munge_sumstats
        p = 2 * norm.sf(np.abs(z)); beta = z / np.sqrt(nn)
        raw = pd.DataFrame({"MarkerName": d["SNP"], "Allele1": [s.lower() for s in a1], "Allele2": [s.lower() for s in a2], "EAF": np.round(rng.uniform(0.01, 0.99, m), 4),
                            "Effect": np.round(beta, 5), "StdErr": np.round(1 / np.sqrt(nn), 5), "P-value": p, "N": nn, "INFO": np.round(rng.uniform(0.86, 1.02, m), 3)})
        raw.loc[raw.index[5::97], "P-value"] = np.nan; raw.loc[raw.index[6::131], "INFO"] = np.nan
        raw.to_csv(os.path.join(ssd, f"{t}.raw.txt"), sep=" ", index=False, na_rep="NA")
    # other shapes of raw input
    z = e[:, 0] * 1.4; nn = np.full(m, 1000.0); p = 2 * norm.sf(np.abs(z))
    base = pd.DataFrame({"SNP": d["SNP"], "A1": d["A1"], "A2": d["A2"]})
    x = base.assign(OR=np.round(np.exp(z / 30), 4), P=p, N_CAS=rng.integers(300, 400, m), N_CON=rng.integers(500, 700, m)); x.to_csv(os.path.join(ssd, "or.txt"), sep="\t", index=False)
    x = base.assign(Z=np.round(z, 4), P=p, N=rng.integers(800, 1000, m))
    x.loc[x.index[7], "P"] = 0; x.loc[x.index[8], "P"] = 1.5; x.loc[x.index[9], "P"] = -0.2; x.loc[x.index[11], "P"] = 1; x.loc[x.index[12], "P"] = 1e-320; x.loc[x.index[13], "P"] = 5e-324
    x.loc[x.index[20], "A1"] = "AT"; x.loc[x.index[21], "A2"] = "D"; x.loc[x.index[22], ["A1", "A2"]] = ["A", "T"]; x.loc[x.index[23], ["A1", "A2"]] = ["g", "c"]; x.loc[x.index[24], ["A1", "A2"]] = ["a", "c"]
    x = pd.concat([x, x.iloc[[30, 31, 30]]], ignore_index=True)
    x.to_csv(os.path.join(ssd, "z.txt.gz"), sep="\t", index=False, compression="gzip")
    with bz2.open(os.path.join(ssd, "z.txt.bz2"), "wt") as f: x.to_csv(f, sep="\t", index=False)
    x = base.assign(LOG_ODDS=np.round(z / 30, 5), PVAL=p, NSTUDY=rng.integers(1, 9, m)); x.to_csv(os.path.join(ssd, "nstudy.txt"), sep="\t", index=False)
    x = base.assign(BETA=np.round(z / 30, 5), P=p, MAF=np.round(rng.uniform(0.0, 0.5, m), 3), INFO1=np.round(rng.uniform(0.5, 1, m), 3), INFO2=np.round(rng.uniform(0.5, 1.1, m), 3))
    x.loc[x.index[40], "MAF"] = 1.4; x.loc[x.index[41], "INFO1"] = 2.5; x.loc[x.index[42], "INFO2"] = -0.5; x.loc[x.index[43], "INFO1"] = np.nan
    x.to_csv(os.path.join(ssd, "info.txt"), sep="\t", index=False, na_rep=".")
    x = pd.DataFrame({"CHR": d["CHR"], "SNP": d["SNP"], "BP": d["BP"], "A1": d["A1"], "A2": d["A2"], "FRQ_A_3491": np.round(rng.uniform(0.05, 0.95, m), 3), "FRQ_U_4513": np.round(rng.uniform(0.05, 0.95, m), 3),
                      "INFO": np.round(rng.uniform(0.8, 1, m), 3), "OR": np.round(np.exp(z / 30), 4), "SE": 0.03, "P": p, "Nca": rng.integers(3000, 3491, m), "Nco": rng.integers(4000, 4513, m)})
    x.to_csv(os.path.join(ssd, "daner.txt"), sep="\t", index=False)
    x = base.assign(P=p); x.to_csv(os.path.join(ssd, "a1inc.txt"), sep="\t", index=False)
    x = base.assign(BETA=np.round(z / 30, 5), P=["x" if i == 3 else str(v) for i, v in enumerate(p)], N=1000); x.to_csv(os.path.join(ssd, "badp.txt"), sep="\t", index=False)
    x = base.assign(BETA=np.round(z / 30, 5), Z=np.round(z, 3), P=p, N=1000); x.to_csv(os.path.join(ssd, "two_signed.txt"), sep="\t", index=False)
    x = base.assign(BETA=np.round(z / 30 + 0.5, 5), P=p, N=1000); x.to_csv(os.path.join(ssd, "median.txt"), sep="\t", index=False)
    x = base.assign(b=np.round(z / 30, 5), p=p, n=rng.integers(100, 1000, m)).rename(columns={"SNP": "rsid", "A1": "effect_allele", "A2": "other_allele"}); x.to_csv(os.path.join(ssd, "names.txt"), sep="\t", index=False)
    al = bim[["SNP", "A1", "A2"]].iloc[::2].copy(); al.loc[al.index[5], ["A1", "A2"]] = ["A", "C"]; al.to_csv(os.path.join(ssd, "merge_alleles.txt"), sep="\t", index=False)
    # annotations as make_annot takes them
    with open(os.path.join(data, "regions.bed"), "w") as f:
        for c in (1, 2, 3):
            b = bim[bim.CHR == c].BP.values
            for i in range(10, len(b) - 40, 60): f.write(f"chr{c}\t{b[i] - 1}\t{b[i + 25]}\n")
            f.write(f"chr{c}\t{b[20]}\t{b[45]}\n")
    with open(os.path.join(data, "genes.txt"), "w") as f, open(os.path.join(data, "gene_coord.txt"), "w") as g:
        g.write("GENE\tCHR\tSTART\tEND\n")
        for c in (1, 2, 3):
            b = bim[bim.CHR == c].BP.values
            for i in range(0, len(b) - 30, 45):
                g.write(f"G{c}_{i}\t{c}\t{b[i]}\t{b[i + 12]}\n")
                if (i // 45) % 3 != 1: f.write(f"G{c}_{i}\n")
    with open(os.path.join(data, "cts.ldcts"), "w") as f:
        f.write("cell_zero\tdata/cell0.\ncell_one\tdata/cell1.\nboth\tdata/cell0.,data/cell1.\n")
    # a set of annotations with a missing value in its .annot file: the overlap table then has empty fields
    for c in (1, 2, 3):
        for suf in (".l2.ldscore.gz", ".l2.M", ".l2.M_5_50"): shutil.copy(os.path.join(work, f"data/annot.{c}{suf}"), os.path.join(work, f"data/gap.{c}{suf}"))
        t = gzip.open(os.path.join(data, f"annot.{c}.annot.gz"), "rt").read().split("\n")
        if c == 3: r = t[7].split("\t"); r[5] = "NA"; t[7] = "\t".join(r)
        with gzip.open(os.path.join(work, f"data/gap.{c}.annot.gz"), "wt") as g: g.write("\n".join(t))
        for suf in (".l2.ldscore.gz", ".l2.M", ".l2.M_5_50", ".annot.gz"): shutil.copy(os.path.join(work, f"data/gap.{c}{suf}"), os.path.join(data, f"gap.{c}{suf}"))      # inputs of the tests too
    for f in ("ss", "regions.bed", "genes.txt", "gene_coord.txt", "cts.ldcts"):
        s, t = os.path.join(data, f), os.path.join(work, "data", f)
        shutil.copytree(s, t) if os.path.isdir(s) else shutil.copy(s, t)
simulate()
n1 = len(calls)

# ---------------------------------------------------------------- heritability
R = "--ref-ld-chr ld/base. --w-ld-chr ld/w."
for name, a in [
    ("A", f"--h2 data/ss/A.sumstats.gz {R}"), ("B", f"--h2 data/ss/B.sumstats.gz {R}"), ("C", f"--h2 data/ss/C.sumstats.gz {R}"), ("null", f"--h2 data/ss/null.sumstats.gz {R}"),
    ("big", f"--h2 data/ss/big.sumstats.gz {R}"), ("A_int1", f"--h2 data/ss/A.sumstats.gz {R} --intercept-h2 1"), ("A_int", f"--h2 data/ss/A.sumstats.gz {R} --intercept-h2 1.05"),
    ("A_noint", f"--h2 data/ss/A.sumstats.gz {R} --no-intercept"), ("A_twostep", f"--h2 data/ss/A.sumstats.gz {R} --two-step 5"), ("A_twostep_big", f"--h2 data/ss/A.sumstats.gz {R} --two-step 1000"),
    ("A_chisq", f"--h2 data/ss/A.sumstats.gz {R} --chisq-max 6"), ("A_blocks", f"--h2 data/ss/A.sumstats.gz {R} --n-blocks 37"), ("A_blocks_many", f"--h2 data/ss/A.sumstats.gz {R} --n-blocks 5000"),
    ("A_M", f"--h2 data/ss/A.sumstats.gz {R} --M 1234.5"), ("A_notM", f"--h2 data/ss/A.sumstats.gz {R} --not-M-5-50"),
    ("C_liab", f"--h2 data/ss/C.sumstats.gz {R} --samp-prev 0.3 --pop-prev 0.01"), ("C_liab_int", f"--h2 data/ss/C.sumstats.gz {R} --samp-prev 0.5 --pop-prev 0.2 --intercept-h2 1"),
    ("A_print", f"--h2 data/ss/A.sumstats.gz {R} --print-cov --print-delete-vals"),
    ("A_single", "--h2 data/ss/A.sumstats.gz --ref-ld ld/base.3 --w-ld ld/w.3"), ("amb", f"--h2 data/ss/amb.sumstats.gz {R}"), ("A_w_same", "--h2 data/ss/A.sumstats.gz --ref-ld-chr ld/base. --w-ld-chr ld/base."),
    ("part", "--h2 data/ss/A.sumstats.gz --ref-ld-chr data/annot. --w-ld-chr ld/w."),
    ("part_overlap", "--h2 data/ss/A.sumstats.gz --ref-ld-chr data/annot. --w-ld-chr ld/w. --overlap-annot --frqfile-chr data/panel."),
    ("part_overlap_coef", "--h2 data/ss/A.sumstats.gz --ref-ld-chr data/annot. --w-ld-chr ld/w. --overlap-annot --frqfile-chr data/panel. --print-coefficients --print-cov --print-delete-vals"),
    ("part_overlap_notM", "--h2 data/ss/B.sumstats.gz --ref-ld-chr data/annot. --w-ld-chr ld/w. --overlap-annot --not-M-5-50"),
    ("part_two_sets", "--h2 data/ss/A.sumstats.gz --ref-ld-chr data/annot.,data/cell0. --w-ld-chr ld/w. --overlap-annot --frqfile-chr data/panel. --print-coefficients"),
    ("part_single", "--h2 data/ss/A.sumstats.gz --ref-ld data/annot.3 --w-ld ld/w.3 --overlap-annot --frqfile data/panel.3"),
    ("part_liab", "--h2 data/ss/C.sumstats.gz --ref-ld-chr data/annot. --w-ld-chr ld/w. --samp-prev 0.3 --pop-prev 0.01"),
    ("part_int", "--h2 data/ss/A.sumstats.gz --ref-ld-chr data/annot. --w-ld-chr ld/w. --intercept-h2 1 --chisq-max 9"),
    ("part_big", "--h2 data/ss/big.sumstats.gz --ref-ld-chr data/annot. --w-ld-chr ld/w."),
    ("part_gap", "--h2 data/ss/A.sumstats.gz --ref-ld-chr data/gap. --w-ld-chr ld/w. --overlap-annot --not-M-5-50 --print-coefficients"),
    ("bins", "--h2 data/ss/A.sumstats.gz --ref-ld-chr ld/bins. --w-ld-chr ld/w."), ("bins_overlap", "--h2 data/ss/B.sumstats.gz --ref-ld-chr ld/bins. --w-ld-chr ld/w. --overlap-annot --not-M-5-50 --print-coefficients"),
    ("pq", "--h2 data/ss/A.sumstats.gz --ref-ld ld/v_pq --w-ld ld/w.3"), ("cts_ld", "--h2 data/ss/A.sumstats.gz --ref-ld ld/v_cts_two --w-ld ld/w.3"),
    ("err_no_w", "--h2 data/ss/A.sumstats.gz --ref-ld-chr ld/base."), ("err_both_ref", f"--h2 data/ss/A.sumstats.gz {R} --ref-ld ld/base.3"), ("err_prev", f"--h2 data/ss/A.sumstats.gz {R} --samp-prev 0.3"),
    ("err_no_file", f"--h2 data/ss/none.sumstats.gz {R}"), ("err_no_ld", "--h2 data/ss/A.sumstats.gz --ref-ld-chr ld/none. --w-ld-chr ld/w."), ("err_w_two", "--h2 data/ss/A.sumstats.gz --ref-ld-chr ld/base. --w-ld-chr ld/w.,ld/base."),
    ("err_M", f"--h2 data/ss/A.sumstats.gz {R} --M 1,2"), ("err_overlap_no_frq", "--h2 data/ss/A.sumstats.gz --ref-ld-chr data/annot. --w-ld-chr ld/w. --overlap-annot"),
    ("err_prev_range", f"--h2 data/ss/C.sumstats.gz {R} --samp-prev 0.3 --pop-prev 1.5"), ("err_h2_rg", f"--h2 data/ss/A.sumstats.gz --rg data/ss/A.sumstats.gz,data/ss/B.sumstats.gz {R}"),
    ("err_collinear", "--h2 data/ss/A.sumstats.gz --ref-ld-chr ld/base.,ld/base. --w-ld-chr ld/w."),
]:
    call(f"h2_{name}", L, f"{a} --out h2/{name}")
# ---------------------------------------------------------------- genetic correlation
S = lambda *t: ",".join(f"data/ss/{x}.sumstats.gz" for x in t)
for name, a in [
    ("AB", f"--rg {S('A', 'B')} {R}"), ("AA", f"--rg {S('A', 'A')} {R}"), ("ABCnull", f"--rg {S('A', 'B', 'C', 'null', 'big')} {R}"),
    ("int", f"--rg {S('A', 'B', 'C')} {R} --intercept-h2 1,1,1 --intercept-gencov 0,0,0"), ("int_part", f"--rg {S('A', 'B', 'C')} {R} --intercept-h2 1,1.02,1 --intercept-gencov 0,0.1,N0.05"),
    ("noint", f"--rg {S('A', 'B')} {R} --no-intercept"), ("prev", f"--rg {S('C', 'B', 'A')} {R} --samp-prev 0.3,nan,0.5 --pop-prev 0.01,nan,0.1"),
    ("print", f"--rg {S('A', 'B')} {R} --print-cov --print-delete-vals"), ("nocheck", f"--rg {S('A', 'B')} {R} --no-check-alleles"),
    ("twostep", f"--rg {S('A', 'B')} {R} --two-step 4"), ("chisq", f"--rg {S('A', 'B')} {R} --chisq-max 5"), ("blocks", f"--rg {S('A', 'B')} {R} --n-blocks 20"),
    ("null", f"--rg {S('null', 'A', 'B')} {R}"), ("part", f"--rg {S('A', 'B')} --ref-ld-chr data/annot. --w-ld-chr ld/w."), ("bins", f"--rg {S('A', 'B', 'C')} --ref-ld-chr ld/bins. --w-ld-chr ld/w."), ("single", f"--rg {S('A', 'B')} --ref-ld ld/base.3 --w-ld ld/w.3"),
    ("missing_file", f"--rg {S('A', 'none', 'B')} {R}"), ("ambiguous", f"--rg {S('A', 'amb')} {R}"), ("ambiguous_first", f"--rg {S('amb', 'A', 'B')} {R}"), ("mismatch", f"--rg {S('A', 'mis', 'C')} {R}"), ("mismatch_nocheck", f"--rg {S('A', 'mis')} {R} --no-check-alleles"), ("err_one", f"--rg {S('A')} {R}"), ("err_int_len", f"--rg {S('A', 'B')} {R} --intercept-h2 1"),
]:
    call(f"rg_{name}", L, f"{a} --out rg/{name}")
# ---------------------------------------------------------------- cell types
for name, a in [("cts", ""), ("cts_all", "--print-all-cts"), ("cts_int", "--intercept-h2 1"), ("cts_notM", "--not-M-5-50"), ("cts_chisq", "--chisq-max 8"), ("cts_big", "")]:
    t = "big" if name == "cts_big" else "A"
    call(name, L, f"--h2-cts data/ss/{t}.sumstats.gz --ref-ld-chr data/annot. --w-ld-chr ld/w. --ref-ld-chr-cts data/cts.ldcts {a} --out cts/{name}")
call("cts_err_no_cts", L, "--h2-cts data/ss/A.sumstats.gz --ref-ld-chr data/annot. --w-ld-chr ld/w. --out cts/err_no_cts")
# ---------------------------------------------------------------- munging
M_ = "munge_sumstats"
for name, a in [
    ("A", "--sumstats data/ss/A.raw.txt"), ("B", "--sumstats data/ss/B.raw.txt"), ("A_chunk", "--sumstats data/ss/A.raw.txt --chunksize 100"), ("A_info", "--sumstats data/ss/A.raw.txt --info-min 0.95 --maf-min 0.2"),
    ("A_n", "--sumstats data/ss/A.raw.txt --N 5000"), ("A_nmin", "--sumstats data/ss/A.raw.txt --n-min 800"), ("A_keepmaf", "--sumstats data/ss/A.raw.txt --keep-maf"),
    ("A_merge", "--sumstats data/ss/A.raw.txt --merge-alleles data/ss/merge_alleles.txt"), ("A_merge_chunk", "--sumstats data/ss/B.raw.txt --merge-alleles data/ss/merge_alleles.txt --chunksize 250"),
    ("A_noalleles", "--sumstats data/ss/A.raw.txt --no-alleles"), ("A_ignore", "--sumstats data/ss/A.raw.txt --ignore INFO,EAF"),
    ("or", "--sumstats data/ss/or.txt"), ("or_ncas", "--sumstats data/ss/or.txt --N-cas 350 --N-con 600 --ignore N_CAS,N_CON"), ("z_gz", "--sumstats data/ss/z.txt.gz"), ("z_bz2", "--sumstats data/ss/z.txt.bz2"),
    ("z_chunk", "--sumstats data/ss/z.txt.gz --chunksize 7"), ("nstudy", "--sumstats data/ss/nstudy.txt --N 1000"), ("nstudy_min", "--sumstats data/ss/nstudy.txt --N 1000 --nstudy-min 4"),
    ("info_list", "--sumstats data/ss/info.txt --N 1000 --info-list INFO1,INFO2"), ("info_one", "--sumstats data/ss/info.txt --N 1000 --info INFO1 --ignore INFO2"), ("info_frq", "--sumstats data/ss/info.txt --N 1000 --ignore INFO1,INFO2 --frq MAF --maf-min 0.05"),
    ("daner", "--sumstats data/ss/daner.txt --daner"), ("daner_n", "--sumstats data/ss/daner.txt --daner-n"), ("a1inc", "--sumstats data/ss/a1inc.txt --a1-inc --N 1000"),
    ("signed", "--sumstats data/ss/two_signed.txt --signed-sumstats Z,0"), ("signed_ignore", "--sumstats data/ss/two_signed.txt --ignore Z"), ("names", "--sumstats data/ss/names.txt --snp rsid --a1 effect_allele --a2 other_allele --p p --N-col n --signed-sumstats b,0"),
    ("median_shift", "--sumstats data/ss/median.txt --signed-sumstats BETA,0.5"),
    ("err_two_signed", "--sumstats data/ss/two_signed.txt"), ("err_median", "--sumstats data/ss/median.txt"), ("err_badp", "--sumstats data/ss/badp.txt"), ("err_no_n", "--sumstats data/ss/a1inc.txt --a1-inc"),
    ("err_no_signed", "--sumstats data/ss/a1inc.txt --N 1000"), ("err_no_file", "--sumstats data/ss/none.txt"), ("err_noalleles_merge", "--sumstats data/ss/A.raw.txt --no-alleles --merge-alleles data/ss/merge_alleles.txt"),
    ("err_daner_both", "--sumstats data/ss/daner.txt --daner --daner-n"), ("err_signed_arg", "--sumstats data/ss/two_signed.txt --signed-sumstats Z"), ("err_all_filtered", "--sumstats data/ss/A.raw.txt --info-min 5"),
]:
    call(f"munge_{name}", M_, f"{a} --out munge/{name}")
call("munge_err_no_out", M_, "--sumstats data/ss/A.raw.txt")
call("h2_munged", L, f"--h2 munge/A.sumstats.gz {R} --out h2/munged")
call("rg_munged", L, f"--rg munge/A_merge.sumstats.gz,munge/A_merge_chunk.sumstats.gz {R} --out rg/munged")
# ---------------------------------------------------------------- annotations
A_ = "make_annot"
for c in (1, 2, 3):
    call(f"annot_bed_{c}", A_, f"--bed-file data/regions.bed --bimfile data/panel.{c}.bim --annot-file annot/bed.{c}.annot.gz")
call("annot_bed_nomerge", A_, "--bed-file data/regions.bed --nomerge --bimfile data/panel.3.bim --annot-file annot/nomerge.3.annot")
call("annot_genes", A_, "--gene-set-file data/genes.txt --gene-coord-file data/gene_coord.txt --windowsize 5000 --bimfile data/panel.3.bim --annot-file annot/genes.3.annot.gz")
call("annot_genes_w0", A_, "--gene-set-file data/genes.txt --gene-coord-file data/gene_coord.txt --windowsize 0 --bimfile data/panel.2.bim --annot-file annot/genes.2.annot")
call("l2_made_annot", L, "--bfile data/panel.3 --l2 --ld-wind-cm 1 --annot annot/bed.3.annot.gz --thin-annot --out ld/made.3")
run_all(n1)

# ---------------------------------------------------------------- the corrections of the default mode
# Three errors of the original are corrected by default (docs/LDSC_NOTES.md). Their answer key is
# the original with the same three lines changed, on the calls they concern; names start with fixed_.
patched = os.path.join(os.path.dirname(work), "ldsc_patched")
if os.path.exists(patched): shutil.move(patched, patched + ".old." + str(os.getpid()))
# first the two corrections that concern p-values (validation/public/patch_tiny_p.py copies the tree), then the three lines
subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../public/patch_tiny_p.py"), "/opt/ldsc", patched], check=True)
def patch(rel, old, new):
    p = os.path.join(patched, rel); t = open(p).read(); assert t.count(old) == 1, (rel, old); open(p, "w").write(t.replace(old, new))
patch("ldscore/sumstats.py", "how='left').loc[:,1:])", "how='left').iloc[:,1:])")
patch("ldscore/sumstats.py", "loop['Z2'] = _align_alleles(loop.Z2, alleles)", "loop['Z2'] = _align_alleles(loop.Z2, alleles[_filter_alleles(alleles)])")
patch("munge_sumstats.py", "            if numc > 1:", "            if numc > 1 and head != 'INFO':")
patch("munge_sumstats.py", "not np.issubdtype(dat[c].dtype, np.number)]", "not all(np.issubdtype(t, np.number) for t in np.atleast_1d(dat[c].dtypes))]")
for p in ("ldsc", "munge_sumstats"):
    w = os.path.join(os.path.dirname(work), "run_" + p + "_patched.sh")
    open(w, "w").write(f"#!/bin/sh\nexport PATH=/opt/ref/bin:$PATH OMP_NUM_THREADS=1\nexec /opt/ref/bin/python {patched}/{p}.py \"$@\"\n"); os.chmod(w, 0o755)
    PROG[p + "_fixed"] = w
n2 = len(calls)
C = "--ref-ld-chr data/annot. --w-ld-chr ld/w. --ref-ld-chr-cts data/cts.ldcts"
for name, a in [("cts", f"--h2-cts data/ss/A.sumstats.gz {C}"), ("cts_all", f"--h2-cts data/ss/A.sumstats.gz {C} --print-all-cts"), ("cts_int", f"--h2-cts data/ss/A.sumstats.gz {C} --intercept-h2 1"),
                ("cts_noint", f"--h2-cts data/ss/B.sumstats.gz {C} --no-intercept"), ("cts_notM", f"--h2-cts data/ss/A.sumstats.gz {C} --not-M-5-50"), ("cts_chisq", f"--h2-cts data/ss/A.sumstats.gz {C} --chisq-max 8 --n-blocks 30"),
                ("cts_big", f"--h2-cts data/ss/big.sumstats.gz {C}"), ("cts_many", "--h2-cts data/ss/A.sumstats.gz --ref-ld-chr ld/bins. --w-ld-chr ld/w. --ref-ld-chr-cts data/cts.ldcts --print-all-cts"),
                ("cts_singular", "--h2-cts data/ss/A.sumstats.gz --ref-ld-chr data/annot.,data/cell0. --w-ld-chr ld/w. --ref-ld-chr-cts data/cts.ldcts"),
                ("rg_mismatch", f"--rg {S('A', 'mis', 'C')} {R}"), ("rg_mismatch_two", f"--rg {S('mis', 'B')} {R} --two-step 30"), ("rg_ambiguous", f"--rg {S('amb', 'mis', 'A')} {R}")]:
    call(f"fixed_{name}", "ldsc_fixed", f"{a} --out {'cts' if name.startswith('cts') else 'rg'}/fixed_{name}")
for name, a in [("info_list", "--sumstats data/ss/info.txt --N 1000 --info-list INFO1,INFO2"), ("info_list_min", "--sumstats data/ss/info.txt --N 1000 --info-list INFO1,INFO2 --info-min 0.8 --chunksize 300")]:
    call(f"fixed_munge_{name}", "munge_sumstats_fixed", f"--sumstats data/ss/info.txt --N 1000 {a.split('--N 1000 ')[1]} --out munge/fixed_{name}")
run_all(n2)

with open(os.path.join(root, "calls.tsv"), "w") as f:
    f.write("name\tprogram\targs\tstatus\n")
    for s in status: f.write("\t".join(str(x) for x in s) + "\n")
with open(os.path.join(root, "outputs.tsv"), "w") as f:
    for row in inventory: f.write("\t".join(row) + "\n")
print(len(status), "calls;", sum(1 for s in status if s[3] != 0), "stop with an error")
