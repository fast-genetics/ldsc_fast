#!/usr/bin/env python3
"""Run one command through /usr/bin/time and sample it while it runs.

  sampled.py USAGE.tsv LABEL INTERVAL COMMAND [ARGUMENTS ...]

Appends to USAGE.tsv one row per sample (seconds since the start; CPU seconds so far, memory
in use in MB and threads, summed over the command and every process it started) and a last
row with the totals of /usr/bin/time (wall time, CPU time, peak memory of the largest
process). Prints "wall user sys max_rss_kb" separated by tabs. The command's own output goes
to LABEL.log beside USAGE.tsv. Linux only (reads /proc)."""
import os
import subprocess
import sys
import time

TICK = os.sysconf("SC_CLK_TCK")
PAGE = os.sysconf("SC_PAGE_SIZE")


def tree(pid):
    out, todo = [], [pid]
    while todo:
        p = todo.pop()
        out.append(p)
        try:
            for t in os.listdir(f"/proc/{p}/task"):
                with open(f"/proc/{p}/task/{t}/children") as f:
                    todo.extend(int(c) for c in f.read().split())
        except OSError:
            pass
    return out


def sample(pid):
    cpu = rss = threads = 0
    for p in tree(pid)[1:]:                       # without /usr/bin/time itself
        try:
            with open(f"/proc/{p}/stat") as f:
                v = f.read().rsplit(")", 1)[1].split()
            cpu += int(v[11]) + int(v[12]); rss += int(v[21]); threads += int(v[17])
        except (OSError, IndexError, ValueError):
            pass
    return (f"{cpu / TICK:.2f}", f"{rss * PAGE / 1048576:.0f}", str(threads))


def main():
    usage, label, interval, cmd = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4:]
    if not os.path.exists(usage):
        with open(usage, "w") as f:
            f.write("label\tsample\tseconds\tcpu_s\trss_mb\tthreads\n")
    tfile = usage + "." + label + ".time"
    rows, t0 = [], time.time()
    with open(os.path.join(os.path.dirname(usage), label + ".log"), "w") as log:
        p = subprocess.Popen(["/usr/bin/time", "-f", "%e\t%U\t%S\t%M", "-o", tfile] + cmd, stdout=log, stderr=subprocess.STDOUT)
        while True:
            try:
                p.wait(timeout=interval)
                break
            except subprocess.TimeoutExpired:
                rows.append((f"{time.time() - t0:.2f}",) + sample(p.pid))
    wall = time.time() - t0
    v = open(tfile).read().split("\n")[-2].split("\t")
    os.unlink(tfile)
    with open(usage, "a") as f:
        for i, r in enumerate(rows):
            f.write("\t".join((label, str(i)) + r) + "\n")
        f.write("\t".join((label, "end", f"{wall:.2f}", f"{float(v[1]) + float(v[2]):.2f}", f"{int(v[3]) / 1024:.0f}", "-")) + "\n")
    print("\t".join(v))
    sys.exit(p.returncode)


if __name__ == "__main__":
    main()
