#!/usr/bin/env python
"""Check that threaded gtltcube output is bit-identical to one-thread output.

Runs gtltcube on one FT2 file (normally FSSC weekly file w286) for each
configuration at several thread counts, then compares the cubes:

  1. Threads: every cube made with N threads must be bit-identical to the
     cube made with 1 thread by the same build. This is the hard check:
     the threading must never change the output, on any machine.
  2. Gold (with --gold DIR): the 1-thread cube against the gold-standard
     cube made on the development machine (x86-64 Linux, gcc). On that
     kind of machine they must be identical. On another CPU or compiler
     (Apple silicon, clang) floating-point rounding can differ in the last
     bits for reasons that have nothing to do with threading, so there a
     difference is reported with its size, not treated as a failure.

Cubes are deleted after they are compared (--keep to keep them). A summary
goes to results/<host>/<tag>-check.json next to the run's own results.

Exit status:
  0  every check passed
  1  a threaded cube differs from the 1-thread cube: stop and report it
  2  error (a run failed, a file is missing)
  3  the thread checks passed, but a cube differs from the gold standard on
     a machine where that is possible: send the report

  gold_check.py --scfile lat_spacecraft_weekly_w286_p310_v001.fits \\
      --gold DIR --outdir /tmp/w286 [--threads 1 2 4 8] [--skip-large]

See TESTING.md and doc/proposals/ltcube-pixel-threading.md.
"""

import argparse
import platform
import subprocess
import sys
from pathlib import Path

import ltcube_common as lc
from compare_ltcubes import compare, print_report

# The 0.5-degree phi-binned cubes are about 690 MB each.
LARGE = ("b0.5_p10_z180", "b0.5_p10_z105")


def gold_must_match():
    """True on the kind of machine the gold standard was made on."""
    return sys.platform.startswith("linux") and platform.machine() in ("x86_64", "AMD64")


def default_threads():
    threads = {1, 2, 4, lc.physical_cores()}
    kinds = lc.core_types()
    if kinds and kinds.get("performance"):
        threads.add(kinds["performance"])
    return sorted(t for t in threads if t <= lc.physical_cores() or t == 1)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter,
                                epilog=__doc__.split("\n\n", 1)[1])
    p.add_argument("--scfile", required=True, type=Path, help="FT2 file (week 286)")
    p.add_argument("--gold", type=Path,
                   help="directory with the gold cubes ltcube_<config>.fits")
    p.add_argument("--outdir", required=True, type=Path,
                   help="scratch directory for the cubes")
    p.add_argument("--tag", default="w286", help="results name (default %(default)s)")
    p.add_argument("--threads", type=int, nargs="+",
                   help="thread counts (default: 1, 2, 4, the performance-core "
                        "count on Apple silicon, and the physical core count)")
    p.add_argument("--config", action="append", metavar="NAME",
                   help="only this configuration (repeatable; default all 8)")
    p.add_argument("--skip-large", action="store_true",
                   help="leave out the two b0.5_p10 configurations (690 MB cubes)")
    p.add_argument("--keep", action="store_true", help="keep the cubes")
    p.add_argument("--no-keep-awake", action="store_true")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if not args.scfile.is_file():
        raise SystemExit(f"FT2 file not found: {args.scfile}")
    if args.gold and not args.gold.is_dir():
        raise SystemExit(f"gold directory not found: {args.gold}")
    threads = sorted(set(args.threads or default_threads()) | {1})
    names = [c.name for c in lc.config_matrix(only=args.config)]
    if args.skip_large:
        names = [n for n in names if n not in LARGE]

    # 1. Make the cubes (run_ltcube_matrix does the runs and the logging).
    cmd = [sys.executable, str(lc.HERE / "run_ltcube_matrix.py"),
           "--runner", "gtltcube", "--no-timing", "--scfile", str(args.scfile),
           "--tag", args.tag, "--outdir", str(args.outdir),
           "--nthreads"] + [str(t) for t in threads]
    for n in names:
        cmd += ["--config", n]
    if args.no_keep_awake:
        cmd.append("--no-keep-awake")
    print(f"{len(names)} configurations x threads {threads}: "
          f"{len(names) * len(threads)} gtltcube runs", flush=True)
    if subprocess.run(cmd).returncode != 0:
        print(f"run_ltcube_matrix.py failed; see the logs in {args.outdir}",
              file=sys.stderr)
        return 2

    # 2. Compare.
    summary = {"tag": args.tag, "environment": lc.environment_info(),
               "scfile": str(args.scfile), "gold": str(args.gold) if args.gold else None,
               "gold_must_match": gold_must_match(), "threads": threads,
               "configs": {}}
    thread_fail = gold_diff = False
    for name in names:
        ref = args.outdir / f"ltcube_{name}_t1.fits"
        entry = {"threads": {}, "gold": None}
        if not ref.exists():
            print(f"missing {ref}", file=sys.stderr)
            return 2
        for t in threads[1:]:
            cube = args.outdir / f"ltcube_{name}_t{t}.fits"
            if not cube.exists():
                print(f"missing {cube}", file=sys.stderr)
                return 2
            rep = compare(ref, cube)
            entry["threads"][t] = rep["identical"]
            if not rep["identical"]:
                thread_fail = True
                print_report(rep)
        if args.gold:
            gold = args.gold / f"ltcube_{name}.fits"
            if gold.exists():
                rep = compare(gold, ref)
                entry["gold"] = {"identical": rep["identical"],
                                 "hdus": {h: e.get("COSBINS", {}) for h, e in rep["hdus"].items()
                                          if "COSBINS" in e}}
                if not rep["identical"]:
                    gold_diff = True
                    print_report(rep)
            else:
                entry["gold"] = "missing"
        summary["configs"][name] = entry
        if not args.keep:
            for t in threads:
                (args.outdir / f"ltcube_{name}_t{t}.fits").unlink(missing_ok=True)

    # 3. Report.
    print()
    print(f"{'config':16s} " + " ".join(f"t{t}=t1".rjust(7) for t in threads[1:])
          + "   gold")
    for name, e in summary["configs"].items():
        cols = " ".join(("same" if e["threads"][t] else "DIFF").rjust(7) for t in threads[1:])
        g = e["gold"]
        if g is None:
            gtxt = "-"
        elif g == "missing":
            gtxt = "no gold cube"
        elif g["identical"]:
            gtxt = "identical"
        else:
            rel = max((h.get("max_rel") or 0) for h in g["hdus"].values())
            gtxt = f"differs (max rel {rel:.3g})"
        print(f"{name:16s} {cols}   {gtxt}")

    if thread_fail:
        status, verdict = 1, ("FAIL: a threaded cube differs from the 1-thread "
                              "cube. Stop and send this output.")
    elif gold_diff and gold_must_match():
        status, verdict = 1, ("FAIL: a cube differs from the gold standard on "
                              "x86-64 Linux. Stop and send this output.")
    elif gold_diff:
        status, verdict = 3, ("Threads OK. Some cubes differ from the x86-64 "
                              "Linux gold standard, which can happen on this "
                              f"machine ({platform.machine()}, {sys.platform}). "
                              "Carry on, and send this output.")
    else:
        status, verdict = 0, "PASS: every check identical."
    summary["status"] = status
    out = lc.results_dir() / f"{args.tag}-check.json"
    lc.write_json(out, summary)
    print(f"\n{verdict}\nsummary: {out}")
    return status


if __name__ == "__main__":
    sys.exit(main())
