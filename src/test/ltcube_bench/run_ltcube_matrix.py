#!/usr/bin/env python
"""Run gtltcube (or bench_ltcube) over the configuration matrix and time it.

Each configuration is run --repeats times (default 3), one run at a time.
For each run the wall time, user/system CPU time and peak RSS (from
os.wait4's rusage) are recorded, plus the 1-minute load average just
before it started, so a busy machine shows up in the log. With
--runner bench, bench_ltcube's own read/load/write split is recorded too.

Every output cube gets a manifest (<cube>.manifest.json) with the full
parameter list, the tool, the environment and the input's SHA-256, and
the per-HDU COSBINS digest. If the repeats of one configuration don't give
identical cubes, that is flagged.

Results go to src/test/ltcube_bench/results/<host>/<tag>.json unless
--results is given.

Examples:
  # timing set, full tool, on a slice
  run_ltcube_matrix.py --tag baseline-tool --outdir /scratch/ltc \\
      --tmin 239557417 --tmax 240162217

  # same through bench_ltcube
  run_ltcube_matrix.py --runner bench --tag baseline-bench --outdir ... \\
      --tmin ... --tmax ...

  # speed-up benchmark: each configuration on its own ~5 min slice
  run_ltcube_matrix.py --slices speedup --tag baseline-tool --outdir ...

  # gold standard, outputs only, 4 at a time
  run_ltcube_matrix.py --no-timing --jobs 4 --tag gold --outdir \\
      $CONDA_PREFIX/share/fermitools/data/Likelihood/outref/ltcube_gold

The tool must be on PATH (gtltcube) or found by --bench-exe / $BENCH_LTCUBE
(bench_ltcube), in the active conda environment. See
doc/proposals/ltcube-pixel-threading.md.
"""

import argparse
import concurrent.futures
import sys
from pathlib import Path

import ltcube_common as lc
from compare_ltcubes import cosbins_digest


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--scfile", default=None,
                        help=f"FT2 file (default: outref/{lc.DEFAULT_FT2_NAME})")
    parser.add_argument("--tmin", type=float,
                        help="slice start, MET (default: first START in the FT2 file)")
    parser.add_argument("--tmax", type=float,
                        help="slice end, MET (default: last STOP in the FT2 file)")
    parser.add_argument("--slices", choices=("speedup",),
                        help="give each configuration its own time slice: "
                             "'speedup' uses ltcube_common.SPEEDUP_SLICE_DAYS "
                             "(about 5 min serial each) from --slice-start; "
                             "not allowed with --tmin/--tmax")
    parser.add_argument("--slice-start", type=float, default=lc.SPEEDUP_SLICE_START,
                        help="MET where --slices slices start (default: start of "
                             "weekly file w286)")
    parser.add_argument("--runner", choices=("gtltcube", "bench"), default="gtltcube")
    parser.add_argument("--bench-exe", help="path to bench_ltcube")
    parser.add_argument("--nthreads", type=int, nargs="+", default=None,
                        help="pass nthreads=N (only for builds that have it); "
                             "each value is a separate run")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--no-timing", action="store_true",
                        help="produce outputs only: one run per configuration")
    parser.add_argument("--jobs", type=int, default=1,
                        help="parallel runs; only allowed with --no-timing")
    parser.add_argument("--no-digest", action="store_true",
                        help="don't hash the output cubes")
    parser.add_argument("--outdir", required=True, type=Path,
                        help="directory for the output cubes, manifests and logs")
    parser.add_argument("--tag", required=True,
                        help="name for this set of runs, e.g. baseline or step0")
    parser.add_argument("--results", type=Path,
                        help="results JSON (default results/<host>/<tag>.json)")
    lc.add_matrix_args(parser)
    lc.add_keep_awake_arg(parser)
    args = parser.parse_args(argv)
    if args.jobs > 1 and not args.no_timing:
        parser.error("--jobs > 1 needs --no-timing: timed runs go one at a time")
    if args.slices and (args.tmin is not None or args.tmax is not None):
        parser.error("--slices gives each configuration its own slice; "
                     "don't combine it with --tmin/--tmax")
    if args.no_timing:
        args.repeats = 1
    return args


def output_name(config, nthreads):
    suffix = "" if nthreads is None else f"_t{nthreads}"
    return f"ltcube_{config.name}{suffix}.fits"


def run_one(job, args, scfile, tmin, tmax, bench_exe, common_manifest):
    config, nthreads, slice_ = job
    if slice_ is not None:
        tmin, tmax = slice_
    outfile = args.outdir / output_name(config, nthreads)
    stem = outfile.with_suffix("")
    if args.runner == "gtltcube":
        cmd = lc.gtltcube_command(scfile, outfile, tmin, tmax, config, nthreads)
    else:
        cmd = lc.bench_command(bench_exe, scfile, outfile, tmin, tmax, config,
                               nthreads)

    repeats = []
    digests = []
    for i in range(args.repeats):
        log = Path(f"{stem}.r{i}.log")
        rec = lc.run_timed(cmd, log)
        rec["log"] = str(log)
        if rec["returncode"] != 0:
            tail = log.read_text(errors="replace")[-2000:]
            raise RuntimeError(f"{config.name} t={nthreads}: exit "
                               f"{rec['returncode']}\n{tail}")
        if args.runner == "bench":
            rec["bench"] = lc.parse_bench_log(log)
        if not args.no_digest:
            digests.append(cosbins_digest(outfile))
        repeats.append(rec)
        print(f"  {config.name:14s} t={nthreads!s:4s} repeat {i}: "
              f"{rec['wall_s']:9.2f} s  {rec['maxrss_mb']:8.1f} MB"
              + (f"  load {rec['bench']['load_s']:.2f} s"
                 if rec.get("bench") else ""), flush=True)

    entry = {"config": config.to_dict(), "nthreads": nthreads,
             "tmin": tmin, "tmax": tmax,
             "command": [str(c) for c in cmd], "outfile": str(outfile),
             "repeats": repeats}
    if not args.no_timing:
        entry["wall_s"] = lc.summarize(r["wall_s"] for r in repeats)
        entry["maxrss_mb"] = lc.summarize(r["maxrss_mb"] for r in repeats)
        if args.runner == "bench":
            for phase in ("read_s", "load_s", "write_s", "total_s"):
                entry[phase] = lc.summarize(r["bench"][phase] for r in repeats)
    if digests:
        entry["digest"] = digests[-1]
        entry["repeats_identical"] = all(d == digests[0] for d in digests)
        if not entry["repeats_identical"]:
            print(f"  WARNING: {config.name} repeats gave different cubes",
                  flush=True)

    manifest = dict(common_manifest)
    manifest.update({"config": config.to_dict(), "nthreads": nthreads,
                     "tmin": tmin, "tmax": tmax,
                     "command": entry["command"], "outfile": str(outfile),
                     "digest": entry.get("digest")})
    if args.runner == "gtltcube":
        manifest["creator"] = read_creator(outfile)
        entry["creator"] = manifest["creator"]
    lc.write_json(Path(f"{stem}.manifest.json"), manifest)
    return entry


def read_creator(path):
    from astropy.io import fits
    try:
        return fits.getheader(path, 0).get("CREATOR")
    except OSError:
        return None


def main(argv=None):
    args = parse_args(argv)
    with lc.keep_awake(not args.no_keep_awake) as held:
        return run(args, held)


def run(args, keep_awake_held):
    scfile = Path(args.scfile) if args.scfile else lc.default_ft2()
    if not scfile.is_file():
        raise SystemExit(f"FT2 file not found: {scfile}")
    args.outdir.mkdir(parents=True, exist_ok=True)
    bench_exe = lc.find_bench_exe(args.bench_exe) if args.runner == "bench" else None

    print(f"Reading {scfile} ...", flush=True)
    ft2 = lc.ft2_info(scfile)
    ft2["sha256"] = lc.sha256_file(scfile)
    tmin = args.tmin if args.tmin is not None else ft2["tstart"]
    tmax = args.tmax if args.tmax is not None else ft2["tstop"]

    env = lc.environment_info()
    env["keep_awake"] = keep_awake_held
    env["runner"] = args.runner
    env["tool"] = str(bench_exe) if bench_exe else env["gtltcube"]
    common_manifest = {"tag": args.tag, "environment": env, "input": ft2,
                       "tmin": tmin, "tmax": tmax}

    configs = lc.configs_from_args(args)
    threads = args.nthreads or [None]
    slices = {}
    if args.slices:
        slices = {c.name: lc.speedup_slice(c, args.slice_start, ft2["tstop"])
                  for c in configs}
        common_manifest["slices"] = args.slices
        common_manifest["slice_start"] = args.slice_start
        common_manifest["tmin"] = common_manifest["tmax"] = None
    jobs = [(c, t, slices.get(c.name)) for c in configs for t in threads]
    print(f"{len(jobs)} run(s) x {args.repeats} repeat(s), runner {args.runner}, "
          f"env {env['conda_env']}, " + (
              f"per-config slices from {args.slice_start!r}" if slices
              else f"slice {tmin!r} - {tmax!r}"), flush=True)
    for c in configs:
        if c.name in slices:
            a, b = slices[c.name]
            print(f"  {c.name:14s} {a!r} - {b!r} ({(b - a) / 86400:g} d)")

    results_path = args.results or (lc.results_dir() / f"{args.tag}.json")
    entries = []
    failures = []

    def save(complete):
        # Written after every run, so a long set that dies part way keeps
        # the runs that finished.
        results = dict(common_manifest)
        results.update({"repeats": args.repeats, "timed": not args.no_timing,
                        "complete": complete, "runs": list(entries),
                        "failures": list(failures)})
        lc.write_json(results_path, results)

    if args.jobs > 1:
        with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
            futures = {pool.submit(run_one, j, args, scfile, tmin, tmax,
                                   bench_exe, common_manifest): j for j in jobs}
            for fut in concurrent.futures.as_completed(futures):
                try:
                    entries.append(fut.result())
                except RuntimeError as exc:
                    failures.append(str(exc))
    else:
        for job in jobs:
            try:
                entries.append(run_one(job, args, scfile, tmin, tmax, bench_exe,
                                       common_manifest))
            except RuntimeError as exc:
                failures.append(str(exc))
                print(f"  FAILED: {exc}", file=sys.stderr, flush=True)
            save(complete=False)

    order = {(c.name, t): i for i, (c, t, _) in enumerate(jobs)}
    entries.sort(key=lambda e: order[(e["config"]["name"], e["nthreads"])])
    save(complete=True)

    if not args.no_timing:
        print(f"\n{'config':14s} {'thr':>4s} {'median s':>10s} {'spread':>8s} "
              f"{'RSS MB':>9s}" + ("  {:>8s} {:>8s} {:>8s}".format(
                  "read", "load", "write") if args.runner == "bench" else ""))
        for e in entries:
            line = (f"{e['config']['name']:14s} {e['nthreads']!s:>4s} "
                    f"{e['wall_s']['median']:10.2f} {e['wall_s']['spread']:8.2f} "
                    f"{e['maxrss_mb']['max']:9.1f}")
            if args.runner == "bench":
                line += "  " + " ".join(f"{e[p]['median']:8.2f}"
                                        for p in ("read_s", "load_s", "write_s"))
            print(line)
    print(f"\nresults: {results_path}")
    if failures:
        print(f"{len(failures)} run(s) failed", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
