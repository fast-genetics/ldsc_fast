"""Create just the inputs and command list. Use Python from the pinned reference."""
import bz2
import gzip
import hashlib
import json
from pathlib import Path
from random import Random
import subprocess
import sys

seed = 817231
rng = Random(seed)
data = Path("inputs")
data.mkdir()
calls = []


def put(name, payload):
    if isinstance(payload, str):
        payload = payload.encode()
    (data / name).write_bytes(payload)


def add(name, flags, program="ldsc", out="result"):
    args = flags.split()
    if program == "make_annot":
        args += ["--annot-file", out + ".annot.gz"]
    else:
        args += ["--out", out]
    calls.append([name, program, args])


def munge(name, flags="", file="study"):
    add(name, "--sumstats " + file + " " + flags, "munge_sumstats")


def panel(name, n, m, **settings):
    prefix = data / name
    subprocess.run([sys.executable, "simulate.py", "--out", str(prefix),
                    "--n", str(n), "--m", str(m), "--k", "3", "--seed", str(seed+n),
                    "--missing", "0.021", "--ld", ".74", "--traits", "2",
                    *[s for k, v in settings.items() for s in ("--"+k, str(v))]], check=True)
    bim = "".join(f"8\ts{i+1}\t{i/100:.2f}\t{1+50000*i}\tA\tC\n" for i in range(m))
    put(name + ".bim", bim)
    return bim


bim = panel("panel", 121, 856)
panel("sparse", 57, 153, spectrum="sequencing")
for ext in ("bed", "fam", "bim"):
    b = (data / ("panel."+ext)).read_bytes()
    put("cut."+ext, b[:-33] if ext == "bed" else b)
put("keep", "".join(x.split()[1]+"\n" for x in
                    reversed((data/"panel.fam").read_text().splitlines()[::2])))
put("subset", "".join(f"s{i}\n" for i in range(850, 0, -3)))
put("none", "absent\n")
put("regions", "chr8\t0\t150002\nchr8\t100000\t500000\nchr8\t850001\t850001\n")
put("elsewhere", "chr3\t7\t25\n")
put("genes", "L\nK\nL\n")
put("coords", "GENE CHR START END\nK 8 40 212356\nL 8 915634 1123015\nZ 8 1 4000000\n")
public = Path("cytoBand.txt.gz").read_bytes()
assert hashlib.sha256(public).hexdigest() == "e514e48b0a12a516fd5231b44241a20a282f290bdd6131cadcddc6276ee26082"
put("bands", "".join("\t".join(line.split()[:3])+"\n" for line in
                     gzip.decompress(public).decode().splitlines()
                     if line.startswith("chr8\t") and "gpos" in line))
put("repeat.bim", bim.splitlines(True)[0] + bim)
put("cts", "".join(f"s{i+1} {i%11}\n" for i in range(856)))
ann = ["\t".join([a,b,d,c,"1",str(i%3==0 and 1 or 0)])+"\n" for i,(a,b,c,d,*_) in
       enumerate(map(str.split,bim.splitlines()))]
for file, rows in [("part.8",ann), ("reverse",ann[::-1])]:
    put(file+".annot", "CHR\tSNP\tBP\tCM\tbase\tpulse\n"+"".join(rows))
put("freq.8.frq", "SNP MAF\n"+"".join(f"s{i+1} 0.{1+i%4}\n" for i in range(856)))
put("cells", "band band.\n")
put("map", "SNP A1 A2\n"+"".join(f"s{i} A C\n" for i in range(900,0,-1)))
for t in (1,2):
    lines = (data/f"panel.trait{t}.sumstats.tsv").read_text().splitlines()[1:]
    put(f"trait{t}", "SNP A1 A2 BETA FRQ P N\n"+"".join(
        f"{s} {a} {b} {beta} {freq} {p} {n}\n" for _,_,a,b,beta,_,freq,p,s,n in map(str.split,lines)))
for f in data.glob("*"):
    if f.name.startswith(("panel.", "sparse.")) and f.suffix not in (".bim",".bed",".fam"):
        f.unlink()

head = "SNP A1 A2 BETA P N FRQ INFO NSTUDY\n"
rows = [[f"s{i}", "A","C", str((i%11-5)/500), str(rng.random()**2),
         str(5000+i%21), f"0.{i%9+1}",str(round(.88+rng.random()*.12,5)),str(1+i%4)]
        for i in range(1,146)]


def table(rs, cols=range(9)):
    return "".join(" ".join(r[j] for j in cols)+"\n" for r in rs)


study = head + table(rows)
put("study",study)
put("zipped.gz",gzip.compress(study.encode(),mtime=0))
put("bz.bz2",bz2.compress(study.encode()))
put("mixed",head+table(rows[::-1]+rows[:10])+"x A C NA 0.1 5050 .5 .99 4\ny t a .01 .54 5100 .3 1 3\n")
put("small",study+"low A C .02 8e-541 5100 .34 1 3\nzero C T .01 0 5100 .1 .94 3\n")
put("empty",head+"bad A T 0 .4 5900 .4 1 4\n")
put("custom","MARK X Y E PROB TOTAL AF QUAL K\n"+table(rows))
put("size","SNP A1 A2 BETA P\n"+table(rows,range(5)))
put("cases","SNP A1 A2 BETA P NC NU\n"+table(rows, [0,1,2,3,4,5,5]))
put("daner","SNP A1 A2 BETA P FRQ_U_2400 FRQ_A_3100 Nca Nco\n"+table(rows,[0,1,2,3,4,6,6,5,5]))
put("multi","SNP A1 A2 BETA P N I1 I2\n"+table(rows,[0,1,2,3,4,5,6,7]))
put("signed",study.replace("BETA","ODDS"))
# A second panel of summary-level data with a positive regression slope.
ld = "CHR SNP BP L2\n"
traits = ["SNP A1 A2 N Z\n"]*3
for i in range(1,421):
    score = rng.uniform(1,18)
    ld += f"8 s{i} {i*100} {score:.5f}\n"
    z = rng.gauss(0,(1+.23*score)**.5)
    for j,zj in enumerate((z, .7*z+rng.gauss(0,1), -.4*z+rng.gauss(0,1))):
        flip = j and i%4
        ab = "C A" if flip else "A C"
        traits[j] += f"s{i} {ab} {35000+i} {(-zj if flip else zj):.7f}\n"
put("ref.8.l2.ldscore.gz",gzip.compress(ld.encode(),mtime=0))
for suffix in ("M","M_5_50"):
    put("ref.8.l2."+suffix,"12000\n")
for i,t in enumerate(traits):
    put(f"t{i}",t)
put("wrong",traits[1].replace("s17 C A","s17 A G"))
put("reordered",traits[1].splitlines(True)[0]+"".join(traits[1].splitlines(True)[:0:-1]))
put("dups",traits[0]+traits[0].splitlines(True)[1])
put("missing",traits[0].replace("35004","NA"))
put("unshared",traits[0].replace("\ns","\nx"))

# Dependencies refer to immutable outputs made by the original.
add("public","--bimfile panel.bim --bed-file bands","make_annot","thin")
add("score","--bfile panel --l2 --ld-wind-cm 0.13",out="base.8")
add("strata","--bfile panel --l2 --ld-wind-kb 600 --annot part.8.annot",out="part.8")
add("band","--bfile panel --l2 --ld-wind-snps 15 --annot thin.annot.gz --thin-annot",out="band.8")
for t in (1,2):
    add("prepare"+str(t),"--sumstats trait"+str(t),"munge_sumstats","m"+str(t))
chain = " --ref-ld-chr base. --w-ld-chr base. --n-blocks 11"
add("chain_h","--h2 m1.sumstats.gz"+chain)
add("chain_r","--rg m1.sumstats.gz,m2.sumstats.gz"+chain)
for i,opt in enumerate(["","--print-coefficients --overlap-annot --frqfile-chr freq.",
                        "--overlap-annot --not-M-5-50", "--overlap-annot --frqfile freq.8"]):
    refs = "--ref-ld part.8" if i==3 else "--ref-ld-chr part."
    add(f"partition{i}",f"--h2 m1.sumstats.gz {refs} --w-ld base.8 --n-blocks 13 {opt}")
for i,opt in enumerate(["","--print-all-cts"]):
    add(f"cell{i}","--h2-cts m1.sumstats.gz --ref-ld-chr-cts cells"+chain+" "+opt)
for i,(file,opt) in enumerate([
        ("study",""),("small",""),("mixed",""),("empty",""),("mixed","--merge-alleles map"),
        ("multi","--info-list I1,I2"),("size","--N 6000"),("size","--N-cas 2411 --N-con 5757"),
        ("daner","--daner"),("daner","--daner-n"),("cases","--N-cas-col NC --N-con-col NU"),
        ("custom","--snp MARK --a1 X --a2 Y --p PROB --signed-sumstats E,0 --N-col TOTAL --frq AF --info QUAL --nstudy K"),
        ("signed","--signed-sumstats ODDS,0"),("study","--ignore INFO"),("study","--no-alleles"),
        ("study","--a1-inc"),("study","--keep-maf"),("study","--nstudy-min 2"),
        ("study","--info-min .95"),("study","--maf-min .2"),("study","--n-min 5010"),
        ("study","--chunksize 19"),("study","--keep-ma"),("absent","")]):
    munge(f"m{i}",opt,file)
for i,extra in enumerate(["--bed-file regions","--bed-file regions --nomerge","--bed-file elsewhere",
                          "--gene-set-file genes --gene-coord-file coords --windowsize 2001"]):
    add(f"a{i}","--bimfile panel.bim "+extra,"make_annot")
add("duplicate_bp","--bimfile repeat.bim --bed-file regions","make_annot")
for i,extra in enumerate(["--keep keep","--extract subset","--extract none","--maf .1","--per-allele",
                          "--pq-exp .5","--print-snps subset","--print-snps none","--chunk-size 7",
                          "--annot reverse.annot","--cts-bin cts --cts-breaks 3,7",
                          "--cts-bin cts --cts-breaks 4 --cts-names V --no-print-annot",
                          "--per-allele --pq-exp .4"]):
    add(f"l{i}","--bfile panel --l2 --ld-wind-snps 20 "+extra)
add("truncated","--bfile cut --l2 --ld-wind-snps 19")
add("whole","--bfile sparse --l2 --ld-wind-kb 99999 --yes-really")
add("invalid","--bfile panel --l2 --unknown")
ref = " --ref-ld ref.8 --w-ld ref.8 "
for i,opt in enumerate(["","--M 16000","--no-intercept","--intercept-h2 1.02","--two-step 18",
                        "--samp-prev .4 --pop-prev .13","--chisq-max 17","--n-blocks 1","--print-cov",
                        "--print-delete-vals","--pickle","--not-M-5-50","--invert-anyway"]):
    add(f"h{i}","--h2 t0"+ref+opt)
for file in ("dups","missing","unshared"):
    add(file,"--h2 "+file+ref)
for i,opt in enumerate(["","--no-intercept","--intercept-gencov 0,0","--no-check-alleles","--return-silly-things",
                        "--two-step 14","--print-cov --print-delete-vals","--samp-prev .3,.4 --pop-prev .08,.12"]):
    add(f"r{i}","--rg t0,t1"+ref+opt)
for file in ("wrong","reordered","t1,t2"):
    add("pair_"+file.replace(",","_"),"--rg t0,"+file+ref+"--n-blocks 16")

seen = set()
while len(calls)<3800:
    i = len(calls)
    if i%7 in (0,1,2):
        opts = [f"--chunksize {rng.randrange(18,180)}",f"--info-min {rng.uniform(.8,.95):.4f}",
                f"--maf-min {rng.uniform(.01,.3):.4f}",f"--n-min {rng.randrange(4999,5015)}",
                "--keep-maf","--a1-inc","--ignore NSTUDY"]
        munge(f"clean{i}"," ".join(rng.sample(opts,rng.randint(2,5))),rng.choice(["study","bz.bz2","zipped.gz","mixed"]))
    elif i%7 in (3,4):
        p = rng.choice(["panel","sparse"])
        opts = [f"--chunk-size {rng.randint(3,30)}",f"--maf {rng.uniform(.01,.18):.4f}",
                rng.choice(["--per-allele","--pq-exp .5","--print-snps subset"])]
        if p=="panel":
            opts += ["--keep keep","--extract subset"]
        w = rng.randint(4,33)
        win = rng.choice([f"snps {w}",f"cm {w/100}",f"kb {w*50}"])
        add(f"ld{i}",f"--l2 --bfile {p} --ld-wind-{win} "+" ".join(rng.sample(opts,rng.randint(1,len(opts)))))
    else:
        opts = [f"--chisq-max {rng.randint(14,48)}","--not-M-5-50",f"--M {rng.randint(9000,18000)}",
                "--print-delete-vals","--print-cov",rng.choice(["--no-intercept","--two-step 16"])]
        method = rng.choice(["--h2 t0","--h2 missing","--rg t0,t1","--rg t0,t2","--rg t0,reordered"])
        add(f"fit{i}",method+ref+f"--n-blocks {rng.randint(8,48)} "+" ".join(rng.sample(opts,rng.randint(1,5))))
    key = tuple(calls[-1][2])
    if key in seen:
        calls.pop()
    seen.add(key)
Path("calls.json").write_text(json.dumps(calls))

