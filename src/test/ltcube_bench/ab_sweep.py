#!/usr/bin/env python
"""Interleaved A/B timing of several builds of bench_ltcube on one machine.

Sequential benchmark runs drift by several percent (thermal state, WSL,
background load), so a few-percent difference between two builds can't be
judged from two separate runs. This script builds each variant once, keeps
its bench_ltcube and libLikelihood (.so on Linux, .dylib on macOS), and
then runs every case in shuffled
order, round after round, so drift hits all variants alike.

Subcommands:

  build   Build the variants into --workdir (default ~/ltcube_ab):
            current  the working tree as it is
            stage1   map_tools and Likelihood at --stage1-ref (default:
                     the Stage 1 commits in the plan's revert points)
            noomp    stage1 with OpenMP removed from map_tools, which
                     times like the code before threading
          Files that differ from the ref are swapped in the checkout, the
          bench_ltcube target is built, and the files are put back; the
          script checks that `git diff` is unchanged afterwards. The build
          tree ends up built from the working tree again.

  run     Time every (variant, threads, block size) case on each
          configuration, --rounds times in shuffled order, on 1/--fraction
          of the configuration's speed-up slice. Results go to
          results/<host>/<tag>.json, rewritten after every run;
          --resume continues an interrupted run.

  report  Summarize a results JSON: load() median per case, speed-up
          against noomp, and each block size against the best one.

Don't rebuild the checkout while `run` is going: the saved binaries still
load the other libraries (healpix, astro, tip, ...) from the build tree.

Example, on a new machine (after building the branch and activating the
environment, including `source recipe/activate.sh`):

  ab_sweep.py build
  ab_sweep.py run --tag blocksweep --blocks 1024 2048 4096 8192
  ab_sweep.py report results/$(hostname -s)/blocksweep.json

Linux and macOS. The default thread counts are 1 and the physical core
count; on a hybrid CPU that macOS describes (Apple silicon), also the
performance-core count. Tester instructions: TESTING.md.

See doc/proposals/ltcube-pixel-threading.md (work order step 7).
"""

import argparse
import collections
import hashlib
import json
import os
import random
import shutil
import statistics
import subprocess
import sys
import time
from pathlib import Path

import ltcube_common as lc

SRC = lc.REPO_TOP / "src"
# The Stage 1 commits (plan: Revert points).
DEFAULT_STAGE1_REFS = {
    "map_tools": "4e4d2c4631d79aac6dbcf92658ff2f997987f815",
    "Likelihood": "672ef127846d115802bdab037c832e299a4d046c",
}
# Only sources that go into bench_ltcube matter; docs and results don't.
SWAP_EXCLUDE = ("doc/", "src/test/ltcube_bench/", "src/test/likelihood_test_suite/")
OPENMP_LINK = "\n                      OpenMP::OpenMP_CXX)"
DEFAULT_CONFIGS = ["b1_p0_z180", "b0.5_p0_z180", "b1_p10_z180", "b0.5_p10_z180"]


# ------------------------------------------------------------------ helpers

def git(repo, *args, check=True):
    return subprocess.run(["git", "-C", str(SRC / repo)] + list(args),
                          capture_output=True, text=True, check=check).stdout


def tree_state(repos):
    """Digest of the tracked working-tree changes, to check the restore."""
    h = hashlib.sha256()
    for repo in repos:
        h.update(git(repo, "diff", "HEAD").encode())
    return h.hexdigest()


def default_threads():
    """1, the performance-core count on a hybrid CPU macOS describes, and
    the physical core count."""
    threads = {1, lc.physical_cores()}
    kinds = lc.core_types()
    if kinds and kinds.get("performance"):
        threads.add(kinds["performance"])
    return sorted(threads)


def _macos_busy_cpu_seconds():
    """Non-idle CPU time of all CPUs from the Mach host statistics
    (HOST_CPU_LOAD_INFO: user, system, idle, nice ticks)."""
    import ctypes
    libc = ctypes.CDLL("/usr/lib/libSystem.dylib")
    libc.mach_host_self.restype = ctypes.c_uint
    ticks = (ctypes.c_uint * 4)()
    count = ctypes.c_uint(4)              # HOST_CPU_LOAD_INFO_COUNT
    kr = libc.host_statistics(ctypes.c_uint(libc.mach_host_self()),
                              ctypes.c_int(3),   # HOST_CPU_LOAD_INFO
                              ctypes.byref(ticks), ctypes.byref(count))
    if kr != 0:
        return None
    user, system, _idle, nice = ticks
    return (user + system + nice) / os.sysconf("SC_CLK_TCK")


def busy_cpu_seconds():
    """Total non-idle CPU time of the machine (all CPUs): /proc/stat on
    Linux, the Mach host statistics on macOS. None if unavailable.

    Under WSL this covers the Linux VM only: load from Windows programs
    doesn't show up.
    """
    if lc.IS_MACOS:
        try:
            return _macos_busy_cpu_seconds()
        except (OSError, AttributeError, ValueError):
            return None
    try:
        with open("/proc/stat") as f:
            fields = [int(x) for x in f.readline().split()[1:]]
    except (OSError, ValueError):
        return None
    # user nice system idle iowait irq softirq steal guest guest_nice;
    # guest time is already counted in user.
    busy = sum(fields[:8]) - fields[3] - fields[4]
    return busy / os.sysconf("SC_CLK_TCK")


def reads_schedule(libdir):
    """True if this build's map_tools reads MAP_TOOLS_EXPOSURE_SCHEDULE."""
    with open(Path(libdir) / lc.LIB_LIKELIHOOD, "rb") as f:
        return b"MAP_TOOLS_EXPOSURE_SCHEDULE" in f.read()


def build_dir(args):
    path = Path(args.build_dir) if args.build_dir else lc.REPO_TOP / "RelWithDebInfo"
    if not (path / "CMakeCache.txt").exists():
        raise SystemExit(f"{path} is not a CMake build directory; pass --build-dir")
    return path


def supports_blocksize(exe, libdir):
    """True if this bench_ltcube takes blocksize= (Stage 2 and later)."""
    p = subprocess.run([str(exe)], capture_output=True, text=True,
                       env=lc.variant_env(libdir))
    return "blocksize" in (p.stdout + p.stderr)


# -------------------------------------------------------------------- build

def swap_in(repo, ref, backup):
    """Make repo's tracked files match ref (sources only); return the undo list."""
    undo = []
    for line in git(repo, "diff", "--name-status", "--no-renames", ref).splitlines():
        status, path = line.split("\t", 1)
        if path.startswith(SWAP_EXCLUDE):
            continue
        target = SRC / repo / path
        saved = backup / repo / path
        if target.exists():
            saved.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(target, saved)
        undo.append((target, saved if target.exists() else None))
        if status == "A":            # added since ref: not in ref
            target.unlink()
        else:                        # modified or deleted since ref
            target.parent.mkdir(parents=True, exist_ok=True)
            content = subprocess.run(["git", "-C", str(SRC / repo), "show", f"{ref}:{path}"],
                                     capture_output=True, check=True).stdout
            target.write_bytes(content)
    return undo


def restore(undo):
    """Put the swapped files back, with the current time as their mtime.

    Not the backup's own mtime: that is older than the objects just built
    from the swapped-in sources, and make would then not rebuild them.
    """
    for target, saved in undo:
        if saved is None:
            if target.exists():
                target.unlink()
        else:
            shutil.copyfile(saved, target)
            os.utime(target)


def build_bench(bdir, log):
    jobs = str(os.cpu_count() or 4)
    with open(log, "w") as f:
        r = subprocess.run(["cmake", "--build", str(bdir), "-j", jobs,
                            "--target", "bench_ltcube"], stdout=f, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        raise SystemExit(f"build failed; see {log}")


def has_openmp_loops(bdir):
    """True if map_tools' Exposure.cxx was compiled with OpenMP regions, from
    its object file in the build tree. (libLikelihood itself isn't checked:
    other code linked into it calls OpenMP too.) gcc's regions call
    GOMP_parallel, clang's call __kmpc_fork_call."""
    obj = bdir / "map_tools" / "CMakeFiles" / "map_tools.dir" / "src" / "Exposure.cxx.o"
    if not obj.exists():
        raise SystemExit(f"{obj} not found; is {bdir} the build directory?")
    out = subprocess.run(["nm", str(obj)], capture_output=True, text=True).stdout
    if not out:
        raise SystemExit(f"`nm {obj}` printed nothing; is nm installed?")
    return "GOMP_parallel" in out or "__kmpc_fork_call" in out


def save_variant(bdir, workdir, name, info):
    # A build tree whose configuration didn't regenerate would give the
    # wrong OpenMP setting; catch it rather than time the wrong thing.
    if has_openmp_loops(bdir) != (name != "noomp"):
        raise SystemExit(f"{name}: the build has the wrong OpenMP setting; "
                         f"reconfigure the build directory and try again")
    dest = workdir / name
    dest.mkdir(parents=True, exist_ok=True)
    for f in ("bench_ltcube", lc.LIB_LIKELIHOOD):
        shutil.copy2(bdir / "Likelihood" / f, dest / f)
    info = dict(info, variant=name, built=time.strftime("%Y-%m-%dT%H:%M:%S%z"),
                libLikelihood_sha256=lc.sha256_file(dest / lc.LIB_LIKELIHOOD))
    (dest / "variant.json").write_text(json.dumps(info, indent=2) + "\n")
    print(f"built {name} -> {dest}", flush=True)


def cmd_build(args):
    bdir = build_dir(args)
    workdir = Path(args.workdir).expanduser()
    workdir.mkdir(parents=True, exist_ok=True)
    refs = dict(DEFAULT_STAGE1_REFS)
    for spec in args.stage1_ref or []:
        repo, _, ref = spec.partition("=")
        refs[repo] = ref
    before = tree_state(refs)
    heads = {repo: git(repo, "rev-parse", "HEAD").strip() for repo in refs}
    wanted = args.variants
    backup = workdir / f"backup-{time.strftime('%Y%m%d-%H%M%S')}"
    undo = []
    try:
        if "stage1" in wanted or "noomp" in wanted:
            for repo, ref in refs.items():
                undo += swap_in(repo, ref, backup)
            if "stage1" in wanted:
                build_bench(bdir, workdir / "build_stage1.log")
                save_variant(bdir, workdir, "stage1", {"refs": refs})
            if "noomp" in wanted:
                cml = SRC / "map_tools" / "CMakeLists.txt"
                if not any(t == cml for t, _ in undo):
                    saved = backup / "map_tools" / "CMakeLists.txt"
                    saved.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(cml, saved)
                    undo.append((cml, saved))
                text = cml.read_text()
                if text.count(OPENMP_LINK) != 1:
                    raise SystemExit("can't find the OpenMP link in map_tools/CMakeLists.txt")
                cml.write_text(text.replace(OPENMP_LINK, ")"))
                build_bench(bdir, workdir / "build_noomp.log")
                save_variant(bdir, workdir, "noomp",
                             {"refs": refs, "note": "stage1 without OpenMP in map_tools"})
    finally:
        swapped = bool(undo)
        restore(undo)
        if tree_state(refs) != before:
            raise SystemExit(f"working tree differs after restore! Backup in {backup}")
    # Always end with the build tree matching the working tree.
    build_bench(bdir, workdir / "build_current.log")
    lib = lc.sha256_file(bdir / "Likelihood" / lc.LIB_LIKELIHOOD)
    # noomp always differs (no OpenMP); stage1 differs if any file was swapped.
    for other in (["stage1"] if swapped else []) + ["noomp"]:
        info = workdir / other / "variant.json"
        if other in wanted and info.exists() and json.loads(info.read_text())[
                "libLikelihood_sha256"] == lib:
            raise SystemExit(f"the rebuilt working tree is identical to {other}: the "
                             f"build tree didn't rebuild the restored files")
    if "current" in wanted:
        save_variant(bdir, workdir, "current",
                     {"heads": heads, "dirty": before != hashlib.sha256().hexdigest()})
    if backup.exists():
        shutil.rmtree(backup)


# ---------------------------------------------------------------------- run

def cmd_run(args):
    if not os.environ.get("CALDB"):
        raise SystemExit("CALDB is not set: source recipe/activate.sh after "
                         "activating the environment")
    workdir = Path(args.workdir).expanduser()
    scfile = Path(args.scfile) if args.scfile else lc.default_ft2()
    if not scfile.exists():
        raise SystemExit(f"{scfile} not found (see README: the default input)")
    configs = lc.config_matrix(only=args.config or DEFAULT_CONFIGS)
    threads = args.threads or default_threads()
    variants = {}
    for v in args.variants:
        exe = workdir / v / "bench_ltcube"
        if not exe.exists():
            raise SystemExit(f"{exe} missing; run `ab_sweep.py build` first")
        # Every variant must run its own libLikelihood, not the installed one.
        want = (workdir / v / lc.LIB_LIKELIHOOD).resolve()
        got = lc.loaded_library(exe, lc.variant_env(workdir / v))
        if got is None and lc.IS_MACOS:
            # Untested on a Mac: don't block a run on an unparsed trace.
            print(f"warning: {v}: couldn't tell which {lc.LIB_LIKELIHOOD} "
                  f"bench_ltcube loads; check that noomp is slower than "
                  f"current at 1 thread", file=sys.stderr)
        elif got != want:
            raise SystemExit(f"{v}: bench_ltcube would load {got}, not {want}; "
                             f"the variants would all time the same library")
        variants[v] = (supports_blocksize(exe, workdir / v), reads_schedule(workdir / v))
    if args.schedules != ["static"] and not any(s for _, s in variants.values()):
        print("warning: no variant reads MAP_TOOLS_EXPOSURE_SCHEDULE (the schedule "
              "is compiled in since step 11); --schedules is ignored", file=sys.stderr)
    cases = []
    for v, (blocks_ok, sched_ok) in variants.items():
        for t in ([1] if v == "noomp" else threads):
            for b in (args.blocks if blocks_ok and args.blocks else [None]):
                # The schedule does nothing on one thread. A build that
                # doesn't read the variable runs its compiled-in schedule,
                # recorded as "built-in" (static for stage1, dynamic,64
                # for current since step 11).
                if t == 1:
                    scheds = ["static"]
                elif sched_ok:
                    scheds = args.schedules
                else:
                    scheds = ["built-in"]
                for sch in scheds:
                    cases.append((v, t, b, sch))
    path = Path(args.results) if args.results else lc.results_dir() / f"{args.tag}.json"
    if path.exists() and not args.resume:
        raise SystemExit(f"{path} exists; use --resume or another --tag")
    doc = json.loads(path.read_text()) if path.exists() else {
        "tag": args.tag, "tool": "ab_sweep.py", "environment": lc.environment_info(),
        "physical_cores": lc.physical_cores(), "scfile": str(scfile),
        "fraction": args.fraction, "rounds": args.rounds,
        "variants": {v: json.loads((workdir / v / "variant.json").read_text())
                     if (workdir / v / "variant.json").exists() else {} for v in variants},
        "runs": []}
    done = {(r["round"], r["config"], r["variant"], r["nthreads"], r["blocksize"],
             r.get("schedule", "static")) for r in doc["runs"]}
    outdir = workdir / "out"
    outdir.mkdir(exist_ok=True)
    rng = random.Random(args.seed)
    todo = len(cases) * len(configs) * args.rounds - len(done)
    print(f"{todo} run(s): {len(cases)} cases x {len(configs)} configs x "
          f"{args.rounds} rounds; results {path}", flush=True)
    with lc.keep_awake(not args.no_keep_awake) as held:
        doc["environment"]["keep_awake"] = held
        for rnd in range(args.rounds):
            for cfg in configs:
                tmin, tmax = lc.speedup_slice(cfg)
                tmax = tmin + (tmax - tmin) / args.fraction
                order = cases[:]
                rng.shuffle(order)
                for v, t, b, sch in order:
                    if (rnd, cfg.name, v, t, b, sch) in done:
                        continue
                    outfile = outdir / f"{args.tag}_{v}_t{t}_b{b}_{sch.replace(',', '')}_{cfg.name}.fits"
                    cmd = lc.bench_command(workdir / v / "bench_ltcube", scfile, outfile,
                                           tmin, tmax, cfg, None if v == "noomp" else t)
                    if b is not None:
                        cmd.append(f"blocksize={b}")
                    env = lc.variant_env(workdir / v)
                    if sch != "built-in":
                        env["MAP_TOOLS_EXPOSURE_SCHEDULE"] = sch
                    errfile = outdir / "stderr.txt"
                    busy0 = busy_cpu_seconds()
                    t0 = time.time()
                    with open(errfile, "w") as ef:
                        p = subprocess.Popen(cmd, env=env, stdout=subprocess.PIPE,
                                             stderr=ef, text=True)
                        out = p.stdout.read()
                        _, status, ru = os.wait4(p.pid, 0)
                    wall = time.time() - t0
                    busy1 = busy_cpu_seconds()
                    # Cores used by everything else during the run.
                    background = None
                    if busy0 is not None and busy1 is not None and wall > 0:
                        ours = ru.ru_utime + ru.ru_stime
                        background = max(0.0, (busy1 - busy0 - ours) / wall)
                    p.returncode = os.waitstatus_to_exitcode(status)
                    err = errfile.read_text(errors="replace")
                    bench = next((json.loads(l[len("BENCH_LTCUBE "):]) for l in out.splitlines()
                                  if l.startswith("BENCH_LTCUBE ")), {})
                    if outfile.exists():
                        outfile.unlink()
                    rec = {"round": rnd, "config": cfg.name, "variant": v, "nthreads": t,
                           "blocksize": b, "schedule": sch,
                           "returncode": p.returncode, "wall_s": wall,
                           "user_s": ru.ru_utime, "maxrss_mb": lc.maxrss_mb(ru.ru_maxrss),
                           "load_s": bench.get("load_s"), "read_s": bench.get("read_s"),
                           "write_s": bench.get("write_s"),
                           "nintervals": bench.get("nintervals"),
                           "background_cores": background,
                           "loadavg_1m_before": os.getloadavg()[0]}
                    if p.returncode != 0:
                        rec["stderr_tail"] = err[-2000:]
                    doc["runs"].append(rec)
                    lc.write_json(path, doc)
                    print(json.dumps(rec), flush=True)
                    if p.returncode != 0:
                        raise SystemExit(f"run failed:\n{err[-2000:]}")
    print(f"done; ab_sweep.py report {path}")


# ------------------------------------------------------------------- report

def cmd_report(args):
    """Medians per case. Runs during which other processes used more than
    --busy cores are marked * and left out of the medians, unless that
    would leave a case with no runs; the first column is then the median
    of all runs."""
    doc = json.loads(Path(args.results).read_text())
    env = doc["environment"]
    print(f"{doc['tag']}: {env.get('cpu')} ({doc.get('physical_cores')} cores), "
          f"{env.get('platform')}, 1/{doc['fraction']:g} slices, {doc['rounds']} rounds")
    def busy(r):
        bg = r.get("background_cores")
        return bg is not None and bg > args.busy
    allruns = collections.defaultdict(list)
    for r in doc["runs"]:
        if r["returncode"] == 0:
            allruns[(r["config"], r["variant"], r["nthreads"], r["blocksize"],
                     r.get("schedule", "static"))].append(r)
    g = {}
    nbusy = 0
    for k, rs in allruns.items():
        quiet = [r for r in rs if not busy(r)]
        nbusy += len(rs) - len(quiet)
        g[k] = [r["load_s"] for r in (quiet or rs)]
    bgs = [r["background_cores"] for r in doc["runs"] if r.get("background_cores") is not None]
    if bgs:
        print(f"background load: median {statistics.median(bgs):.2f} cores, max {max(bgs):.2f}; "
              f"{nbusy} of {len(bgs)} runs above {args.busy:g} cores left out (marked *)"
              + ("; WSL: Windows-side load isn't visible" if "microsoft" in
                 str(doc["environment"].get("platform", "")).lower() else ""))
    for cfg in dict.fromkeys(r["config"] for r in doc["runs"]):
        keys = [k for k in g if k[0] == cfg]
        rk = (cfg, "noomp", 1, None, "static")
        ref = statistics.median(g[rk]) if rk in g else None
        nint = next(r["nintervals"] for r in doc["runs"] if r["config"] == cfg)
        print(f"\n{cfg} ({nint} intervals): load() median"
              + (f", speed-up vs noomp ({ref:.2f} s)" if ref else ""))
        best = {}   # fastest block size per (build, threads, schedule)
        for k in keys:
            if k[3] is not None:
                m = statistics.median(g[k])
                best[k[1:3] + k[4:]] = min(best.get(k[1:3] + k[4:], m), m)
        for k in sorted(keys, key=lambda k: (k[1] != "noomp", k[1], k[2], k[4], k[3] or 0)):
            _, v, t, b, sch = k
            m = statistics.median(g[k])
            line = f"  {v:8} t{t:<3} b{str(b):6} {sch:11} {m:8.2f} s"
            if ref:
                line += f"  {ref / m:6.2f}x"
            if b is not None:
                line += f"  {m / best[(v, t, sch)] - 1:+6.1%} vs best block"
            marks = [f"{r['load_s']:.2f}" + ("*" if busy(r) else "") for r in allruns[k]]
            line += f"   [{', '.join(marks)}]"
            print(line)


# --------------------------------------------------------------------- main

def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter,
                                epilog=__doc__.split("\n\n", 1)[1])
    p.add_argument("--workdir", default="~/ltcube_ab",
                   help="where the variant binaries and scratch cubes go (default %(default)s)")
    sub = p.add_subparsers(dest="cmd", required=True)

    b = sub.add_parser("build", help="build the variants")
    b.add_argument("--variants", nargs="+", default=["noomp", "stage1", "current"],
                   choices=["noomp", "stage1", "current"])
    b.add_argument("--stage1-ref", action="append", metavar="REPO=REF",
                   help="override a Stage 1 commit (repos: map_tools, Likelihood)")
    b.add_argument("--build-dir", help="CMake build directory (default <checkout>/RelWithDebInfo)")

    r = sub.add_parser("run", help="run the interleaved timing")
    r.add_argument("--tag", required=True)
    r.add_argument("--variants", nargs="+", default=["noomp", "stage1", "current"])
    r.add_argument("--config", action="append", metavar="NAME",
                   help=f"configuration (repeatable; default {' '.join(DEFAULT_CONFIGS)})")
    r.add_argument("--threads", type=int, nargs="+",
                   help="thread counts (default: 1, the physical core count, and "
                        "on Apple silicon the performance-core count)")
    r.add_argument("--blocks", type=int, nargs="+", default=[1024, 2048, 4096, 8192],
                   help="block sizes for variants that take blocksize= (default %(default)s)")
    r.add_argument("--schedules", nargs="+", default=["static"],
                   help="loop schedules for builds that read MAP_TOOLS_EXPOSURE_SCHEDULE "
                        "(Stage 2 builds before step 11, e.g. static dynamic,64 guided); "
                        "threaded cases only (default %(default)s)")
    r.add_argument("--rounds", type=int, default=3)
    r.add_argument("--fraction", type=float, default=6,
                   help="use 1/FRACTION of each speed-up slice (default %(default)s)")
    r.add_argument("--scfile", help="FT2 file (default: the outref ten-year file)")
    r.add_argument("--results", help="results JSON (default results/<host>/<tag>.json)")
    r.add_argument("--resume", action="store_true", help="continue an interrupted run")
    r.add_argument("--seed", type=int, help="shuffle seed (default: random)")
    lc.add_keep_awake_arg(r)

    rep = sub.add_parser("report", help="summarize a results JSON")
    rep.add_argument("results")
    rep.add_argument("--busy", type=float, default=0.5, metavar="CORES",
                     help="leave out runs during which other processes used more "
                          "than CORES cores (default %(default)s)")

    args = p.parse_args()
    {"build": cmd_build, "run": cmd_run, "report": cmd_report}[args.cmd](args)


if __name__ == "__main__":
    main()
