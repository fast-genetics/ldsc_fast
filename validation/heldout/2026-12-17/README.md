# Independent replay of ldsc_fast 0.1.3

This is a spent set. Use a fresh set for any future independent review.
The report is in [VALIDATION.md](../../../docs/VALIDATION.md#held-out-review).
The comparison rules are in [protocol.md](protocol.md).

## Reproduction

Start in a writable copy of this directory. Use the reference environment from
`container/original/ldsc_original.def` with the working directory mounted and
the upstream source at `/opt/ldsc`. The review used the Docker base
`mambaorg/micromamba:2.0.5-debian12-slim` and its exact `/opt/ref` installation
command (resolved packages in `ref-linux-64.txt`), without installing the optional pip environment. The Python programs
came from an unmodified checkout of CBIIT/ldsc at
`128f99674d5cfb13eaaf60bc889362b4d3b585b4` mounted read-only.
The Python 3.13.18 executable had SHA-256
`0d6ed4353e7fdac4c1c2e92ca588008b6d32a060f2f89ed03d1768cd8514ba8b`.
The three upstream script hashes were

```
4236e817b1c7443131a9f078390072c38bee85112e891c29351e3e7d663b8a25  ldsc.py
3df0cf12bb467dabd2119e4b545d60ca3471ad66d9b9f6cb50b399d8ec906f39  munge_sumstats.py
9d89c0efcb5ffc97b684be6e9d56c5502b0a603325ca4fcd0774964fd3c4fff6  make_annot.py
```

Download the public UCSC hg38 band table. The generator checks the download
and selects positively stained bands on chromosome 8. It uses the simulator
from fast-genetics/skills at b4c64d8 with seed 817231 plus the sample size for
each of two panels. All individuals, variants and traits are synthetic.

```sh
curl -fLSs https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz -o cytoBand.txt.gz
export PATH=/opt/ref/bin:$PATH LC_ALL=C.UTF-8 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=23
export NPY_DISABLE_CPU_FEATURES="AVX512F AVX512CD AVX512_SKX AVX512_CLX AVX512_CNL AVX512_ICL AVX512_SPR"
python generate.py
python run.py pilot
python run.py reference
cmp reference/manifest.jsonl manifest.jsonl
python run.py first /path/to/0.1.3/ldsc_fast
python summary.py first/results.jsonl
python audit.py first
python run.py candidate /path/to/updated/ldsc_fast first
python summary.py candidate/results.jsonl
python audit.py candidate
```

Use fresh output names for later replays. The pilot compares two standalone
runs of each of the first six calls with a third run from a fresh fork with
pandas and scipy.stats already imported. The full reference uses a fresh fork
per call. A standalone LDSC invocation took about 0.9 s before analysis.
The 3,800 commands represent about one hour of sequential standalone calls.
Later stages of a chain use the original stage outputs on both sides so an
early discrepancy cannot change the inputs of a later comparison.

The first manifest line hashes all inputs, derived inputs and scripts. Each
remaining line records the name, upstream program, argument vector, and hashes
of normalized outputs including exit status. The replay rebuilds and checks
the manifest and corrupts byte 10 of an in-memory copy of the public annotation
to check detection before executing either mode.

Each result line contains the call name and the differences from original to
exact, exact to default, and original to default. The candidate adds first to
candidate for exact and default. Each dictionary records every differing file,
with zero-based byte offset and up to 32 bytes on either side, or a missing or
added marker. Empty dictionaries denote identity. The console is tracked
separately under `stdout`. Run `python summary.py FILE --details` for examples.

The archived results are `first.jsonl` and `candidate.jsonl`. Run
`audit.py` on a replay directory to check the separate traceback comparison
and verify that the 640 small-p changes leave all non-p fields intact.
This check preserves traceback headings on both sides. It does not affect
the score computed by the original comparator.

## Checks outside the frozen score

Run `python probes.py /opt/ldsc/ldsc.py` and `python probes.py /path/to/ldsc_fast`
after generating the inputs. To see the old behavior use
`python probes.py /path/to/0.1.3/ldsc_fast baseline`. These six commands
exercise the parser with an actual analysis selected. The first four
should fail with exit 2 and the last two should run.

For an independent check on the 645 changes between modes, use the
`ldsc_patched` directory made beside the work directory by
`validation/golden/make_golden.py`. It applies the same five corrections
to Python LDSC as the bundled default-mode tests. Run

```sh
LDSC=/path/to/ldsc_patched python corrections.py first
```

The review used the patching section of that generator in a separate
directory. All 645 results matched. The replay verified that none of
those calls changed between binaries. This comparison uses the patched
original only for checking documented corrections, after the verdict.
