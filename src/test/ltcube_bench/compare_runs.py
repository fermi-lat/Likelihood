#!/usr/bin/env python
"""Compare a set of runs against a baseline: peak memory, time and output.

Both files are results JSONs from run_ltcube_matrix.py. Runs are matched by
configuration name. Every run in NEW is checked against the baseline run
of the same configuration, whatever its thread count, so a threaded run is
compared with the serial baseline.

Checks, per configuration:
  - Peak RSS (max over repeats). Flagged if it is more than --rss-tol-mb
    (default 1 MB) above the baseline's maximum. Peak RSS repeats to within
    about 0.25 MB, so 1 MB is a real change. Every change is printed, with
    MB and percent, even when it is not flagged.
  - Wall time (median), only when both sets are timed and the new run is
    serial (nthreads None or 1). Flagged if it is slower than the baseline
    median by more than the baseline's spread (max - min), the pass rule in
    doc/proposals/ltcube-pixel-threading.md. Threaded runs show their
    speed-up instead.
  - Output: the COSBINS digests must match when both runs used the same
    time slice. A mismatch is always flagged.

Exit status: 0 nothing flagged, 1 something flagged, 2 error.

  compare_runs.py results/gs66-fafnir/baseline-tool.json \\
      results/gs66-fafnir/step0-tool.json [--rss-tol-mb 1] [--json OUT]
"""

import argparse
import json
import sys


def load(path):
    with open(path) as f:
        return json.load(f)


def peak_rss(entry):
    return max(r["maxrss_mb"] for r in entry["repeats"])


def median_wall(entry):
    if "wall_s" in entry:
        return entry["wall_s"]["median"]
    return None


def same_slice(a, b, set_a, set_b):
    ta = (a.get("tmin", set_a.get("tmin")), a.get("tmax", set_a.get("tmax")))
    tb = (b.get("tmin", set_b.get("tmin")), b.get("tmax", set_b.get("tmax")))
    return None not in ta and ta == tb and \
        set_a["input"]["sha256"] == set_b["input"]["sha256"]


def compare(base, new, rss_tol_mb):
    by_name = {e["config"]["name"]: e for e in base["runs"]}
    rows = []
    flagged = False
    for e in new["runs"]:
        name = e["config"]["name"]
        b = by_name.get(name)
        row = {"config": name, "nthreads": e.get("nthreads"), "flags": []}
        if b is None:
            row["flags"].append("no baseline run")
            rows.append(row)
            continue

        rb, rn = peak_rss(b), peak_rss(e)
        row["rss_base_mb"], row["rss_new_mb"] = rb, rn
        row["rss_delta_mb"] = rn - rb
        row["rss_delta_pct"] = 100.0 * (rn - rb) / rb
        if rn - rb > rss_tol_mb:
            row["flags"].append(f"RSS +{rn - rb:.2f} MB")

        wb, wn = median_wall(b), median_wall(e)
        if wb is not None and wn is not None and base.get("timed") and new.get("timed"):
            row["wall_base_s"], row["wall_new_s"] = wb, wn
            spread = b["wall_s"]["spread"]
            row["wall_base_spread_s"] = spread
            if e.get("nthreads") in (None, 1):
                row["wall_delta_pct"] = 100.0 * (wn - wb) / wb
                if wn - wb > spread:
                    row["flags"].append(
                        f"slower by {wn - wb:.1f} s (baseline spread {spread:.1f} s)")
            else:
                row["speedup"] = wb / wn

        if "digest" in b and "digest" in e:
            if same_slice(b, e, base, new):
                row["output"] = "identical" if b["digest"] == e["digest"] else "DIFFERENT"
                if row["output"] == "DIFFERENT":
                    row["flags"].append("output differs")
            else:
                row["output"] = "not compared (different slice or input)"
        flagged |= bool(row["flags"])
        rows.append(row)
    return rows, flagged


def print_table(rows):
    print(f"{'config':14s} {'thr':>4s} {'RSS base':>9s} {'RSS new':>9s} "
          f"{'dRSS MB':>8s} {'dRSS%':>6s} {'wall base':>10s} {'wall new':>9s} "
          f"{'d% / x':>8s}  output     flags")
    for r in rows:
        if "rss_base_mb" not in r:
            print(f"{r['config']:14s} {r['nthreads']!s:>4s}  " + "; ".join(r["flags"]))
            continue
        wall = ""
        if "wall_new_s" in r:
            tail = (f"{r['wall_delta_pct']:+7.1f}%" if "wall_delta_pct" in r
                    else f"{r['speedup']:7.2f}x")
            wall = f"{r['wall_base_s']:10.1f} {r['wall_new_s']:9.1f} {tail:>8s}"
        else:
            wall = f"{'':10s} {'':9s} {'':8s}"
        print(f"{r['config']:14s} {r['nthreads']!s:>4s} {r['rss_base_mb']:9.2f} "
              f"{r['rss_new_mb']:9.2f} {r['rss_delta_mb']:+8.2f} "
              f"{r['rss_delta_pct']:+6.2f} {wall}  {r.get('output', '-'):10s} "
              + ("; ".join(r["flags"]) or "ok"))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("baseline")
    parser.add_argument("new")
    parser.add_argument("--rss-tol-mb", type=float, default=1.0)
    parser.add_argument("--json", help="write the comparison here")
    args = parser.parse_args(argv)
    try:
        base, new = load(args.baseline), load(args.new)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    rows, flagged = compare(base, new, args.rss_tol_mb)
    print(f"baseline: {args.baseline} ({base['environment'].get('runner')}, "
          f"{base['tag']})\nnew:      {args.new} ({new['environment'].get('runner')}, "
          f"{new['tag']})\n")
    print_table(rows)
    if args.json:
        with open(args.json, "w") as f:
            json.dump({"baseline": args.baseline, "new": args.new,
                       "rss_tol_mb": args.rss_tol_mb, "rows": rows,
                       "flagged": flagged}, f, indent=2)
    print("\nFLAGGED" if flagged else "\nall within tolerance")
    return 1 if flagged else 0


if __name__ == "__main__":
    sys.exit(main())
