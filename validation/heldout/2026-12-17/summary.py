"""Summarise all mismatches. Input is the untouched JSONL emitted by run.py."""
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import sys

path = Path(sys.argv[1])
opener = gzip.open if path.suffix==".gz" else open
with opener(path) as f:
    rows = [json.loads(line) for line in f]
assert len({r[0] for r in rows}) == len(rows)
print(len(rows), "calls")
for i,label in enumerate(["original/exact","exact/default","original/default",
                          "first exact/current exact","first default/current default"],1):
    if len(rows[0])<=i:
        break
    groups = defaultdict(list)
    messages = Counter()
    for row in rows:
        d = row[i]
        files = sorted(set(d)-{"stdout"})
        groups[tuple(files)].append(row[0])
        for key,val in d.items():
            if isinstance(val,list):
                messages[key,val[1][:12],val[2][:12]] += 1
    print(label)
    print("  same including console",sum(not r[i] for r in rows))
    print("  same on contract",len(groups[()]))
    print("  same data and exit", sum(len(v) for k,v in groups.items()
          if all(s.endswith(".log") or s=="argument" for s in k)))
    print("  same exit",sum("exit" not in r[i] for r in rows))
    for files,names in sorted(groups.items(), key=lambda x:-len(x[1])):
        if files:
            print(" ",len(names),",".join(files)," ".join(names[:12]))
    if "--details" in sys.argv:
        for msg,n in messages.most_common(15):
            print(" ",n,msg)
