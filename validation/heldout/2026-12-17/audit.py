"""Additional checks on the preserved run. Keep the frozen scores untouched."""
import json
import re
import sys
from pathlib import Path
from collections import Counter

base = Path(sys.argv[1])
counts = Counter()


def text(path):
    b = path.read_bytes()
    b = re.sub(rb"^(?:Beginning analysis at |Analysis finished at |Conversion finished at |Total time elapsed: ).*\n", b"", b, flags=re.M)
    return re.sub(rb"^(Traceback \(most recent call last\):\n)(?:[ \t].*\n)+", rb"\1", b, flags=re.M)


for line in (base/"results.jsonl").read_text().splitlines():
    name, exact, changes, *_ = json.loads(line)
    ex = base/"exact"/name
    default = base/"default"/name
    if exact and name!="invalid":
        assert set(exact)=={"result.log","stdout"}, name
        for key in exact:
            assert text(ex/key)==text(Path("reference/ref")/name/key), name
        counts["traceback"] += 1
    if not changes:
        continue
    if name in ("m1","m5","pair_wrong","cell0","cell1"):
        counts[name] += 1
        continue
    assert set(changes)=={"result.log","stdout"},name
    for key in changes:
        a,b = [text(d/key).split(b"Summary of Genetic Correlation Results\n") for d in [ex,default]]
        assert len(a)==len(b)==2 and a[0]==b[0],name
        left,right = [s[1].strip().splitlines() for s in (a,b)]
        assert len(left)==len(right) and left[0].split()==right[0].split(),name
        for x,y in zip(left[1:],right[1:]):
            x,y = x.split(),y.split()
            assert x[:5]+x[6:]==y[:5]+y[6:],name
            assert x[5]==y[5] or 0<float(y[5])<.0001,name
    counts["small P"] += 1
print(counts)
