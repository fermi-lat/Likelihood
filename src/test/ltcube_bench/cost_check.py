#!/usr/bin/env python
"""Cost check for the gtltcube benchmarks (work order step 1).

Run on the unmodified build, on an otherwise idle machine. It measures:

  1. the FT2 file's row count, time range and row length;
  2. the per-row LikeExposure::load() cost of every configuration, with
     bench_ltcube on a short slice (default one day);
  3. whether the filtered FT2 read scales with the slice, by also reading
     a longer slice (default one week) and a pre-cut copy of the short
     slice;
  4. the fixed cost of the full tool (start-up, read, write), from one
     gtltcube run of the test-suite configuration on the short slice.

From these it proposes:

  - the timing-set slice: all configurations, through both gtltcube and
    bench_ltcube, --timing-repeats times each, within --timing-budget;
  - the test-suite slice: a serial gtltcube run of --suite-config taking
    --suite-target seconds (the plan asks for 60-90 s);
  - whether the test suite needs a pre-cut FT2 file;
  - the serial time of a full-file run of each configuration, to decide
    whether the gold standard covers the whole file or a slice.

The numbers are estimates from short runs. Check the chosen slices with
run_ltcube_matrix.py before relying on them.

Writes results/<host>/cost_check.json (or --results).
See doc/proposals/ltcube-pixel-threading.md.
"""

import argparse
import shutil
import sys
import tempfile
from pathlib import Path

import ltcube_common as lc

DAY = 86400.0


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--scfile", help=f"FT2 file (default: outref/{lc.DEFAULT_FT2_NAME})")
    parser.add_argument("--bench-exe", help="path to bench_ltcube")
    parser.add_argument("--start", type=float,
                        help="MET where the slices start (default: first START)")
    parser.add_argument("--short-seconds", type=float, default=DAY)
    parser.add_argument("--long-seconds", type=float, default=7 * DAY)
    parser.add_argument("--suite-config", default="b1_p0_z105")
    parser.add_argument("--suite-target", type=float, nargs=2, default=[60.0, 90.0],
                        metavar=("LO", "HI"),
                        help="serial test-suite run time range, seconds")
    parser.add_argument("--timing-budget", type=float, default=3600.0,
                        help="seconds for one pass of the timing set "
                             "(all configs, both runners, all repeats)")
    parser.add_argument("--timing-repeats", type=int, default=3)
    parser.add_argument("--precut-threshold", type=float, default=0.25,
                        help="recommend a pre-cut FT2 file if the read takes "
                             "more than this fraction of the suite target")
    parser.add_argument("--workdir", type=Path,
                        help="scratch directory for cubes and logs "
                             "(default: a temporary directory, removed afterwards)")
    parser.add_argument("--skip-tool", action="store_true",
                        help="don't run gtltcube (fixed cost then comes from "
                             "bench_ltcube alone)")
    parser.add_argument("--results", type=Path)
    lc.add_matrix_args(parser)
    lc.add_keep_awake_arg(parser)
    return parser.parse_args(argv)


def bench(exe, scfile, tmin, tmax, config, workdir, label):
    out = workdir / f"{label}.fits"
    log = workdir / f"{label}.log"
    cmd = lc.bench_command(exe, scfile, out, tmin, tmax, config)
    rec = lc.run_timed(cmd, log)
    if rec["returncode"] != 0:
        raise SystemExit(f"bench_ltcube failed ({label}):\n"
                         + log.read_text(errors="replace")[-2000:])
    rec["bench"] = lc.parse_bench_log(log)
    out.unlink(missing_ok=True)
    b = rec["bench"]
    print(f"  {label:28s} rows {b['nintervals']:7d}  read {b['read_s']:7.2f}  "
          f"load {b['load_s']:8.2f}  write {b['write_s']:6.2f}  "
          f"wall {rec['wall_s']:8.2f} s  RSS {rec['maxrss_mb']:7.1f} MB", flush=True)
    return rec


def write_precut(scfile, out, tmin, tmax, margin=120.0):
    """Copy of the FT2 file with only the rows gtltcube could read for the slice."""
    import numpy as np
    from astropy.io import fits

    with fits.open(scfile, memmap=True) as hdul:
        sc = hdul["SC_DATA"]
        start = np.asarray(sc.data["START"])
        stop = np.asarray(sc.data["STOP"])
        mask = (stop >= tmin - margin) & (start <= tmax + margin)
        hdus = [fits.PrimaryHDU(header=hdul[0].header),
                fits.BinTableHDU(data=sc.data[mask], header=sc.header)]
        hdus += [h.copy() for h in hdul[2:]]
        fits.HDUList(hdus).writeto(out, overwrite=True)
    return int(mask.sum())


def main(argv=None):
    args = parse_args(argv)
    with lc.keep_awake(not args.no_keep_awake) as held:
        return run(args, held)


def run(args, keep_awake_held):
    scfile = Path(args.scfile) if args.scfile else lc.default_ft2()
    if not scfile.is_file():
        raise SystemExit(f"FT2 file not found: {scfile}")
    exe = lc.find_bench_exe(args.bench_exe)
    configs = lc.configs_from_args(args)
    by_name = {c.name: c for c in configs}
    suite = by_name.get(args.suite_config) or lc.config_matrix(
        [1.0, 0.5], [0, 10], [180.0, 105.0], only=[args.suite_config])[0]

    cleanup = args.workdir is None
    workdir = args.workdir or Path(tempfile.mkdtemp(prefix="ltcube_cost_"))
    workdir.mkdir(parents=True, exist_ok=True)

    env = lc.environment_info()
    env["keep_awake"] = keep_awake_held
    env["bench_ltcube"] = str(exe)
    print(f"env {env['conda_env']}  cpu {env['cpu']}  bench {exe}")
    print(f"Reading {scfile} ...", flush=True)
    ft2 = lc.ft2_info(scfile)
    ft2["sha256"] = lc.sha256_file(scfile)
    print(f"  {ft2['nrows']} rows, {ft2['span_days']:.1f} days, median row "
          f"{ft2['row_seconds_median']:g} s (min {ft2['row_seconds_min']:g}, "
          f"max {ft2['row_seconds_max']:g})", flush=True)

    start = args.start if args.start is not None else ft2["tstart"]
    short = (start, start + args.short_seconds)
    long_ = (start, start + args.long_seconds)
    out = {"environment": env, "input": ft2, "short_slice": short,
           "long_slice": long_, "per_config": {}}

    try:
        print(f"\nPer-row load() cost, short slice {short[0]!r} - {short[1]!r}:")
        for c in configs:
            rec = bench(exe, scfile, *short, c, workdir, f"short_{c.name}")
            b = rec["bench"]
            n = max(b["nintervals"], 1)
            out["per_config"][c.name] = {
                "config": c.to_dict(), "short": rec,
                "load_per_row_s": b["load_s"] / n,
                "write_s": b["write_s"], "setup_s": b["setup_s"],
                "read_s": b["read_s"], "maxrss_mb": rec["maxrss_mb"],
            }
        if suite.name not in out["per_config"]:
            rec = bench(exe, scfile, *short, suite, workdir, f"short_{suite.name}")
            b = rec["bench"]
            out["per_config"][suite.name] = {
                "config": suite.to_dict(), "short": rec,
                "load_per_row_s": b["load_s"] / max(b["nintervals"], 1),
                "write_s": b["write_s"], "setup_s": b["setup_s"],
                "read_s": b["read_s"], "maxrss_mb": rec["maxrss_mb"]}
        suite_short = out["per_config"][suite.name]

        print("\nFT2 read scaling:")
        rec_long = bench(exe, scfile, *long_, suite, workdir, f"long_{suite.name}")
        precut = workdir / "ft2_precut_short.fits"
        nprecut = write_precut(scfile, precut, *short)
        rec_pre = bench(exe, precut, *short, suite, workdir, f"precut_{suite.name}")
        precut.unlink(missing_ok=True)
        read_full = suite_short["read_s"]
        read_long = rec_long["bench"]["read_s"]
        read_pre = rec_pre["bench"]["read_s"]
        out["read_scaling"] = {"short_read_s": read_full, "long_read_s": read_long,
                               "precut_read_s": read_pre, "precut_rows": nprecut,
                               "long": rec_long, "precut": rec_pre}

        tool = None
        if not args.skip_tool:
            print("\nFull-tool fixed cost:")
            log = workdir / "tool_short.log"
            cube = workdir / "tool_short.fits"
            rec = lc.run_timed(lc.gtltcube_command(scfile, cube, *short, suite), log)
            if rec["returncode"] != 0:
                raise SystemExit("gtltcube failed:\n"
                                 + log.read_text(errors="replace")[-2000:])
            cube.unlink(missing_ok=True)
            print(f"  gtltcube {suite.name:19s} wall {rec['wall_s']:8.2f} s  "
                  f"RSS {rec['maxrss_mb']:7.1f} MB", flush=True)
            tool = rec
            out["tool_short"] = rec
    finally:
        if cleanup:
            shutil.rmtree(workdir, ignore_errors=True)

    # ------------------------------------------------------------- estimates
    rows_per_second = suite_short["short"]["bench"]["nintervals"] / args.short_seconds
    suite_load_short = suite_short["short"]["bench"]["load_s"]
    if tool:
        tool_fixed = tool["wall_s"] - suite_load_short
    else:
        b = suite_short["short"]["bench"]
        tool_fixed = suite_short["short"]["wall_s"] - b["load_s"]
    bench_fixed = suite_short["short"]["wall_s"] - suite_load_short

    def fixed_for(name, runner_fixed):
        pc = out["per_config"][name]
        return runner_fixed - suite_short["write_s"] + pc["write_s"]

    names = [c.name for c in configs]
    fixed_per_pass = sum(fixed_for(n, tool_fixed) + fixed_for(n, bench_fixed)
                         for n in names)
    per_row_per_pass = sum(2 * out["per_config"][n]["load_per_row_s"] for n in names)
    per_pass_budget = args.timing_budget / args.timing_repeats
    timing_rows = (per_pass_budget - fixed_per_pass) / per_row_per_pass
    timing_rows = max(0, int(timing_rows))
    timing_seconds = timing_rows / rows_per_second

    suite_per_row = suite_short["load_per_row_s"]
    suite_rows = [max(0, int((t - tool_fixed) / suite_per_row)) for t in args.suite_target]
    suite_seconds = [r / rows_per_second for r in suite_rows]

    read_fraction = read_full / args.suite_target[0]
    read_scales = read_long > 2.0 * read_full
    precut_needed = (read_fraction > args.precut_threshold) and not read_scales

    full_file = {n: fixed_for(n, tool_fixed)
                 + ft2["nrows"] * out["per_config"][n]["load_per_row_s"]
                 for n in names}

    out["estimates"] = {
        "accepted_rows_per_second_of_data": rows_per_second,
        "tool_fixed_s": tool_fixed, "bench_fixed_s": bench_fixed,
        "timing_set": {"rows": timing_rows, "seconds": timing_seconds,
                       "tmin": start, "tmax": start + timing_seconds,
                       "budget_s": args.timing_budget,
                       "repeats": args.timing_repeats},
        "test_suite": {"config": suite.name, "target_s": args.suite_target,
                       "rows": suite_rows, "seconds": suite_seconds,
                       "tmin": start,
                       "tmax": [start + s for s in suite_seconds]},
        "precut": {"read_s": read_full, "read_fraction_of_target": read_fraction,
                   "read_scales_with_slice": read_scales,
                   "recommended": precut_needed},
        "full_file_serial_s": full_file,
    }
    results_path = args.results or (lc.results_dir() / "cost_check.json")
    lc.write_json(results_path, out)

    # ---------------------------------------------------------------- report
    print(f"\n{'config':14s} {'ms/row':>9s} {'write s':>8s} {'RSS MB':>8s} "
          f"{'full file h':>12s}")
    for n in names:
        pc = out["per_config"][n]
        print(f"{n:14s} {1e3 * pc['load_per_row_s']:9.3f} {pc['write_s']:8.2f} "
              f"{pc['maxrss_mb']:8.1f} {full_file[n] / 3600:12.2f}")
    print(f"\naccepted rows per day of data: {rows_per_second * DAY:.0f}")
    print(f"gtltcube fixed cost ({suite.name}): {tool_fixed:.2f} s; "
          f"bench_ltcube fixed cost: {bench_fixed:.2f} s")
    print(f"FT2 read: short slice {read_full:.2f} s, long slice {read_long:.2f} s, "
          f"pre-cut {read_pre:.2f} s -> "
          + ("scales with the slice" if read_scales else "does NOT scale with the slice"))
    print(f"\nTiming set ({len(names)} configs x 2 runners x "
          f"{args.timing_repeats} repeats in {args.timing_budget:.0f} s): "
          f"{timing_rows} rows = {timing_seconds / DAY:.2f} days, "
          f"tmin={start!r} tmax={start + timing_seconds!r}")
    print(f"Test-suite slice ({suite.name}, {args.suite_target[0]:g}-"
          f"{args.suite_target[1]:g} s serial): {suite_rows[0]}-{suite_rows[1]} rows = "
          f"{suite_seconds[0] / DAY:.1f}-{suite_seconds[1] / DAY:.1f} days")
    print(f"Pre-cut FT2 for the test suite: "
          f"{'RECOMMENDED' if precut_needed else 'not needed'} "
          f"(read is {100 * read_fraction:.0f}% of {args.suite_target[0]:g} s)")
    print(f"\nresults: {results_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
