#!/usr/bin/env python
"""Pool an ab_sweep.py results JSON across configurations.

`ab_sweep.py report` lists every case separately, and single cases at high
thread counts vary by 10-25% from run to run. This script pools the
medians so machines can be compared on the questions of work order
step 11, and prints the tables that go into results/README.md:

  - block size: for each (threads, schedule), the geometric mean over
    configurations of time / best block size;
  - schedule: for each thread count, the geometric mean over
    configurations and block sizes of time / static;
  - thread scaling: best block size at each (threads, schedule), as a
    speed-up over `current` at 1 thread and over `noomp`;
  - run-to-run spread (max/min of the repeats) per thread count;
  - other variants (noomp, stage1): median load() per configuration.

Usage: pool_sweep.py results/<host>/blocksweep.json [--variant current]
"""

import argparse
import json
import math
import statistics
from collections import defaultdict


def gmean(xs):
    xs = list(xs)
    return math.exp(sum(math.log(x) for x in xs) / len(xs)) if xs else float("nan")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("results", help="ab_sweep.py results JSON")
    p.add_argument("--variant", default="current",
                   help="blocked variant to analyse (default: current)")
    args = p.parse_args(argv)

    with open(args.results) as f:
        doc = json.load(f)
    samples = defaultdict(list)
    for r in doc["runs"]:
        if r.get("returncode", 0) != 0:
            continue
        key = (r["config"], r["variant"], r["nthreads"], r["blocksize"], r["schedule"])
        samples[key].append(r["load_s"])
    med = {k: statistics.median(v) for k, v in samples.items()}

    v = args.variant
    mine = [k for k in med if k[1] == v]
    configs = sorted({k[0] for k in mine})
    threads = sorted({k[2] for k in mine})
    blocks = sorted({k[3] for k in mine})
    scheds = {t: sorted({k[4] for k in mine if k[2] == t}) for t in threads}

    def best(c, t, s):
        return min(med[(c, v, t, b, s)] for b in blocks if (c, v, t, b, s) in med)

    env = doc.get("environment", {})
    print(f"{doc.get('tag')}: {env.get('cpu')}, {env.get('host')}, "
          f"1/{doc.get('fraction')} slices, {doc.get('rounds')} rounds, "
          f"configs {', '.join(configs)}")

    print("\nBlock size: time / best block, geometric mean over configurations")
    print("  threads schedule    " + "".join(f"{b:>8}" for b in blocks))
    pooled = defaultdict(list)
    for t in threads:
        for s in scheds[t]:
            row = []
            for b in blocks:
                rel = [med[(c, v, t, b, s)] / best(c, t, s) for c in configs
                       if (c, v, t, b, s) in med]
                row.append(gmean(rel))
                if t > 1:
                    pooled[b].extend(rel)
            print(f"  t{t:<6} {s:<12}" + "".join(f"{x:8.3f}" for x in row))
    if pooled:
        print("  pooled, threads > 1  " + "".join(f"{gmean(pooled[b]):8.3f}" for b in blocks))

    multi = [t for t in threads if t > 1 and len(scheds[t]) > 1]
    if multi:
        print("\nSchedule: time / static (same configuration, threads, block), "
              "geometric mean; cells faster than static")
        for t in multi:
            for s in scheds[t]:
                if s == "static":
                    continue
                rel = [med[(c, v, t, b, s)] / med[(c, v, t, b, "static")]
                       for c in configs for b in blocks
                       if (c, v, t, b, s) in med and (c, v, t, b, "static") in med]
                print(f"  t{t:<6} {s:<12}{gmean(rel):7.3f}   "
                      f"{sum(x < 1 for x in rel)}/{len(rel)} faster")

    print("\nThread scaling (best block): speed-up over current t1 | over noomp")
    for c in configs:
        t1 = best(c, 1, "static") if (c, v, 1, blocks[0], "static") in med else None
        noomp = med.get((c, "noomp", 1, None, "static"))
        cells = []
        for t in threads:
            if t == 1:
                continue
            for s in scheds[t]:
                bt = best(c, t, s)
                a = f"{t1 / bt:.2f}" if t1 else "-"
                b = f"{noomp / bt:.1f}" if noomp else "-"
                cells.append(f"t{t}/{s.split(',')[0][:3]} {a}|{b}")
        print(f"  {c:<14} t1 {t1:6.2f} s  " + "  ".join(cells))

    print("\nRun-to-run spread (max/min of repeats), median and worst")
    for t in threads:
        sp = [max(x) / min(x) for k, x in samples.items()
              if k[1] == v and k[2] == t and len(x) > 1]
        if sp:
            print(f"  t{t:<6} {statistics.median(sp):.2f}  {max(sp):.2f}")

    others = sorted({k[1] for k in med} - {v})
    if others:
        print("\nOther variants: median load() in s")
        for o in others:
            for c in configs:
                cells = [f"t{k[2]} {med[k]:.2f}" for k in sorted(med, key=lambda k: k[2])
                         if k[0] == c and k[1] == o]
                print(f"  {o:<8} {c:<14} " + "  ".join(cells))


if __name__ == "__main__":
    main()
