"""Shared helpers for the gtltcube benchmark harness.

See doc/proposals/ltcube-pixel-threading.md, "Implementation plan".

Everything is found through the active conda environment ($CONDA_PREFIX,
PATH, PFILES); nothing here names a particular environment.
"""

import hashlib
import itertools
import json
import os
import platform
import shutil
import socket
import statistics
import subprocess
import sys
import tempfile
import time
import base64
import contextlib
from dataclasses import dataclass, asdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
LIKELIHOOD_DIR = HERE.parents[2]          # src/Likelihood
REPO_TOP = LIKELIHOOD_DIR.parents[1]      # top of the ScienceTools checkout

# Ten years of FSSC weekly FT2 files, merged by merge_ft2.py. (The older
# ft2_10years_reduced.fits lacks RA_ZENITH/DEC_ZENITH, which gtltcube needs.)
DEFAULT_FT2_NAME = "ft2_weekly_w009-w552_p310.fits"

# Platform differences the scripts care about.
IS_MACOS = sys.platform == "darwin"
LIB_LIKELIHOOD = "libLikelihood.dylib" if IS_MACOS else "libLikelihood.so"
LIBRARY_PATH_VAR = "DYLD_LIBRARY_PATH" if IS_MACOS else "LD_LIBRARY_PATH"


def variant_env(libdir, base=None):
    """Environment that makes bench_ltcube load libdir's libLikelihood.

    The library path variable alone isn't enough on Linux: a binary linked
    with an old-style DT_RPATH (conda-forge's LDFLAGS pass
    --disable-new-dtags, and the build tree's rpath starts with
    $CONDA_PREFIX/lib) searches its RPATH before LD_LIBRARY_PATH, so it
    would load the installed libLikelihood whatever the variant. LD_PRELOAD
    comes before RPATH. Check the result with loaded_library().
    """
    env = dict(os.environ if base is None else base)
    env[LIBRARY_PATH_VAR] = str(libdir)
    if not IS_MACOS:
        lib = str(Path(libdir) / LIB_LIKELIHOOD)
        env["LD_PRELOAD"] = " ".join(p for p in (lib, env.get("LD_PRELOAD", "")) if p)
    return env


def loaded_library(exe, env):
    """The libLikelihood file exe really loads under env (resolved path);
    None if the loader's output doesn't say.

    Runs exe with no arguments (it prints its usage) with the loader's
    tracing on and reads which file it loaded. Linux: LD_DEBUG=libs, the
    file the loader initialized. Not ldd: with LD_PRELOAD set, ldd runs the
    preloaded library's static initializers, which abort outside a normal
    run. macOS: DYLD_PRINT_LIBRARIES=1, which prints each image loaded
    ("dyld: loaded: <path>" before macOS 12, "dyld[pid]: <uuid> <path>"
    since). Needs CALDB set, as any run does.
    """
    trace = {"DYLD_PRINT_LIBRARIES": "1"} if IS_MACOS else {"LD_DEBUG": "libs"}
    p = subprocess.run([str(exe)], env=dict(env, **trace),
                       capture_output=True, text=True)
    return parse_loaded_library(p.stderr)


def parse_loaded_library(stderr, macos=IS_MACOS):
    """The libLikelihood path in a loader trace (see loaded_library)."""
    for line in stderr.splitlines():
        line = line.rstrip()
        if not line.endswith(LIB_LIKELIHOOD if not macos else "libLikelihood.dylib"):
            continue
        if macos:
            if line.startswith("dyld") and "/" in line:
                return Path(line[line.index("/"):]).resolve()
        elif "calling init:" in line:
            return Path(line.split("calling init:", 1)[1].strip()).resolve()
    return None


def maxrss_mb(ru_maxrss):
    """ru_maxrss in MB: Linux reports KiB, macOS reports bytes."""
    return ru_maxrss / (1024.0 * 1024.0) if IS_MACOS else ru_maxrss / 1024.0


# ---------------------------------------------------------------- environment

def conda_prefix():
    prefix = os.environ.get("CONDA_PREFIX")
    if not prefix:
        raise SystemExit("CONDA_PREFIX is not set; activate a Fermitools "
                         "environment first.")
    return Path(prefix)


def outref_dir():
    return conda_prefix() / "share" / "fermitools" / "data" / "Likelihood" / "outref"


def default_ft2():
    return outref_dir() / DEFAULT_FT2_NAME


def hostname():
    return socket.gethostname().split(".")[0]


def results_dir():
    """Machine-specific timing logs: src/test/ltcube_bench/results/<host>/."""
    path = HERE / "results" / hostname()
    path.mkdir(parents=True, exist_ok=True)
    return path


def _sysctl(name):
    """Value of a macOS sysctl as a string, or None."""
    try:
        out = subprocess.run(["sysctl", "-n", name], capture_output=True,
                             text=True, timeout=10)
    except (OSError, subprocess.TimeoutExpired):
        return None
    value = out.stdout.strip()
    return value if out.returncode == 0 and value else None


def physical_cores():
    """Physical cores (not SMT threads); os.cpu_count() if unknown."""
    if IS_MACOS:
        n = _sysctl("hw.physicalcpu")
        return int(n) if n and n.isdigit() else os.cpu_count()
    cores = set()
    base = Path("/sys/devices/system/cpu")
    for cpu in base.glob("cpu[0-9]*"):
        f = cpu / "topology" / "core_cpus_list"
        if not f.exists():
            f = cpu / "topology" / "thread_siblings_list"
        try:
            cores.add(f.read_text().strip())
        except OSError:
            pass
    return len(cores) or os.cpu_count()


def core_types():
    """Cores of each kind on a hybrid CPU, e.g. {"performance": 4,
    "efficiency": 6} on an Apple M4, or None if not known. Only macOS
    reports this (hw.perflevelN); Linux under WSL doesn't."""
    if not IS_MACOS:
        return None
    names = {0: "performance", 1: "efficiency"}
    found = {}
    for level, name in names.items():
        n = _sysctl(f"hw.perflevel{level}.physicalcpu")
        if n and n.isdigit():
            found[name] = int(n)
    return found if len(found) > 1 else None


def cpu_model():
    if IS_MACOS:
        return (_sysctl("machdep.cpu.brand_string") or platform.processor()
                or platform.machine())
    try:
        with open("/proc/cpuinfo") as f:
            for line in f:
                if line.startswith("model name"):
                    return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or platform.machine()


def environment_info():
    tool = shutil.which("gtltcube")
    return {
        "host": hostname(),
        "cpu": cpu_model(),
        "ncpu": os.cpu_count(),
        "physical_cores": physical_cores(),
        "core_types": core_types(),
        "machine": platform.machine(),
        "platform": platform.platform(),
        "conda_env": os.environ.get("CONDA_DEFAULT_ENV"),
        "conda_prefix": os.environ.get("CONDA_PREFIX"),
        "gtltcube": tool,
        "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
        "git_head": git_head(),
        "date": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    }


def git_head():
    try:
        out = subprocess.run(["git", "-C", str(LIKELIHOOD_DIR), "rev-parse", "HEAD"],
                             capture_output=True, text=True, check=True)
        dirty = subprocess.run(["git", "-C", str(LIKELIHOOD_DIR), "status",
                                "--porcelain", "--untracked-files=no"],
                               capture_output=True, text=True, check=True)
        return out.stdout.strip() + ("+dirty" if dirty.stdout.strip() else "")
    except (OSError, subprocess.CalledProcessError):
        return None


def find_bench_exe(explicit=None):
    """Locate bench_ltcube: --bench-exe, $BENCH_LTCUBE, PATH, then build dirs."""
    candidates = []
    if explicit:
        candidates.append(Path(explicit))
    if os.environ.get("BENCH_LTCUBE"):
        candidates.append(Path(os.environ["BENCH_LTCUBE"]))
    on_path = shutil.which("bench_ltcube")
    if on_path:
        candidates.append(Path(on_path))
    for build in ("RelWithDebInfo", "Release", "build", "_build", "Debug"):
        candidates.append(REPO_TOP / build / "Likelihood" / "bench_ltcube")
    for path in candidates:
        if path.is_file() and os.access(path, os.X_OK):
            return path.resolve()
    raise SystemExit("bench_ltcube not found. Build it (it is a target in "
                     "src/Likelihood/CMakeLists.txt) and pass --bench-exe or "
                     "set BENCH_LTCUBE.")


# --------------------------------------------------------------------- inputs

def _cache_file():
    base = Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache"))
    path = base / "ltcube_bench" / "sha256.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


def sha256_file(path):
    """SHA-256 of a file, cached by (realpath, size, mtime)."""
    path = Path(path).resolve()
    st = path.stat()
    key = f"{path}|{st.st_size}|{st.st_mtime_ns}"
    cache_path = _cache_file()
    try:
        cache = json.loads(cache_path.read_text())
    except (OSError, ValueError):
        cache = {}
    if key in cache:
        return cache[key]
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 22), b""):
            h.update(block)
    digest = h.hexdigest()
    cache[key] = digest
    try:
        cache_path.write_text(json.dumps(cache, indent=1))
    except OSError:
        pass
    return digest


def ft2_info(path, table="SC_DATA"):
    """Row count, time range and typical row length of an FT2 file."""
    import numpy as np
    from astropy.io import fits

    with fits.open(path, memmap=True) as hdul:
        data = hdul[table].data
        start = np.asarray(data["START"], dtype=np.float64)
        stop = np.asarray(data["STOP"], dtype=np.float64)
        livetime = np.asarray(data["LIVETIME"], dtype=np.float64)
    dt = stop - start
    return {
        "path": str(Path(path).resolve()),
        "size_bytes": Path(path).stat().st_size,
        "nrows": int(start.size),
        "tstart": float(start[0]),
        "tstop": float(stop[-1]),
        "row_seconds_median": float(np.median(dt)),
        "row_seconds_min": float(dt.min()),
        "row_seconds_max": float(dt.max()),
        "rows_with_zero_livetime": int(np.count_nonzero(livetime == 0)),
        "span_days": float((stop[-1] - start[0]) / 86400.0),
    }


# -------------------------------------------------------------- configuration

@dataclass(frozen=True)
class Config:
    binsz: float
    phibins: int
    zmax: float
    zmin: float = 0.0
    dcostheta: float = 0.025

    @property
    def name(self):
        return f"b{self.binsz:g}_p{self.phibins}_z{self.zmax:g}"

    def params(self):
        return {"binsz": self.binsz, "phibins": self.phibins, "zmax": self.zmax,
                "zmin": self.zmin, "dcostheta": self.dcostheta}

    def to_dict(self):
        d = asdict(self)
        d["name"] = self.name
        return d


def config_matrix(binsz=(1.0, 0.5), phibins=(0, 10), zmax=(180.0, 105.0),
                  zmin=0.0, dcostheta=0.025, only=None):
    configs = [Config(b, p, z, zmin, dcostheta)
               for b, p, z in itertools.product(binsz, phibins, zmax)]
    if only:
        wanted = set(only)
        unknown = wanted - {c.name for c in configs}
        if unknown:
            raise SystemExit(f"unknown configuration(s): {sorted(unknown)}; "
                             f"known: {[c.name for c in configs]}")
        configs = [c for c in configs if c.name in wanted]
    return configs


# Speed-up benchmark slices: days of data per configuration, sized so the
# serial run takes about 5 minutes on gs66-fafnir (i7-11800H). Derived
# 2026-11-19 from the full-file serial times (results/gs66-fafnir/
# fullfile-serial.json: 0.56, 0.56, 4.52, 3.29, 4.29, 3.97 ms/row) and,
# for b0.5_p10, the cost check (20.98, 18.37 ms/row), at 2,432 rows/day.
# Keep these fixed: changing them changes the baseline.
SPEEDUP_SLICE_DAYS = {
    "b1_p0_z180": 220, "b1_p0_z105": 220,
    "b1_p10_z180": 27, "b1_p10_z105": 38,
    "b0.5_p0_z180": 29, "b0.5_p0_z105": 31,
    "b0.5_p10_z180": 6, "b0.5_p10_z105": 7,
}
# Start of FSSC weekly file w286 (the weekly gold-standard week).
SPEEDUP_SLICE_START = 406685155.6320159


def speedup_slice(config, start=SPEEDUP_SLICE_START, file_tstop=None):
    """(tmin, tmax) of a configuration's speed-up benchmark slice."""
    try:
        days = SPEEDUP_SLICE_DAYS[config.name]
    except KeyError:
        raise SystemExit(f"no speed-up slice defined for {config.name}")
    tmax = start + days * 86400.0
    if file_tstop is not None and tmax > file_tstop:
        raise SystemExit(f"{config.name}: slice ends at {tmax!r}, after the "
                         f"FT2 file's last STOP {file_tstop!r}")
    return start, tmax


def add_matrix_args(parser):
    g = parser.add_argument_group("configuration matrix")
    g.add_argument("--binsz", type=float, nargs="+", default=[1.0, 0.5])
    g.add_argument("--phibins", type=int, nargs="+", default=[0, 10])
    g.add_argument("--zmax", type=float, nargs="+", default=[180.0, 105.0])
    g.add_argument("--zmin", type=float, default=0.0)
    g.add_argument("--dcostheta", type=float, default=0.025)
    g.add_argument("--config", action="append", metavar="NAME",
                   help="only run this configuration (e.g. b1_p0_z105); "
                        "repeatable")


def configs_from_args(args):
    return config_matrix(args.binsz, args.phibins, args.zmax, args.zmin,
                         args.dcostheta, args.config)


# ----------------------------------------------------------------- processes

def _system_pfiles():
    pfiles = os.environ.get("PFILES", "")
    if ";" in pfiles:
        return pfiles.split(";", 1)[1]
    sys_dir = conda_prefix() / "share" / "fermitools" / "syspfiles"
    return str(sys_dir) if sys_dir.is_dir() else pfiles


def run_timed(cmd, log_path, env_extra=None):
    """Run cmd with stdout/stderr to log_path; return timing and rusage.

    Each call gets its own empty user PFILES directory, so the tool starts
    from the system parameter defaults and parallel runs don't share a
    .par file.

    The command runs under _launch.py, a fresh small process that times it
    and reads its rusage. Forking the tool from this (possibly large)
    process directly would inflate its peak RSS; see _launch.py.
    """
    env = dict(os.environ)
    if env_extra:
        env.update({k: str(v) for k, v in env_extra.items()})
    with tempfile.TemporaryDirectory(prefix="ltcube_pf_") as pfdir:
        env["PFILES"] = f"{pfdir};{_system_pfiles()}"
        rusage_path = Path(pfdir) / "rusage.json"
        launcher = [sys.executable, "-I", str(HERE / "_launch.py"),
                    str(rusage_path), "--"]
        with open(log_path, "w") as log:
            load_before = os.getloadavg()[0]
            proc = subprocess.run(launcher + [str(c) for c in cmd], stdout=log,
                                  stderr=subprocess.STDOUT, env=env)
        if proc.returncode != 0 or not rusage_path.is_file():
            raise RuntimeError(f"launcher failed (exit {proc.returncode}) for "
                               f"{cmd[0]}; see {log_path}")
        r = json.loads(rusage_path.read_text())
    return {
        "returncode": r["returncode"],
        "wall_s": r["wall_s"],
        "user_s": r["user_s"],
        "sys_s": r["sys_s"],
        "maxrss_mb": r["maxrss_kb"] / 1024.0,   # _launch.py reports KiB on every platform
        "loadavg_1m_before": load_before,
    }


def gtltcube_command(scfile, outfile, tmin, tmax, config, nthreads=None):
    cmd = ["gtltcube", f"scfile={scfile}", f"outfile={outfile}",
           f"tmin={tmin!r}", f"tmax={tmax!r}",
           f"binsz={config.binsz:g}", f"dcostheta={config.dcostheta:g}",
           f"phibins={config.phibins}", f"zmin={config.zmin:g}",
           f"zmax={config.zmax:g}", "chatter=1", "clobber=yes", "mode=h"]
    if nthreads is not None:
        cmd.append(f"nthreads={nthreads}")
    return cmd


def bench_command(exe, scfile, outfile, tmin, tmax, config, nthreads=None):
    cmd = [str(exe), f"scfile={scfile}", f"tmin={tmin!r}", f"tmax={tmax!r}",
           f"binsz={config.binsz:g}", f"dcostheta={config.dcostheta:g}",
           f"phibins={config.phibins}", f"zmin={config.zmin:g}",
           f"zmax={config.zmax:g}"]
    if outfile:
        cmd.append(f"outfile={outfile}")
    if nthreads is not None:
        cmd.append(f"nthreads={nthreads}")
    return cmd


def parse_bench_log(log_path):
    """Return the JSON record bench_ltcube printed, or None."""
    for line in Path(log_path).read_text(errors="replace").splitlines():
        if line.startswith("BENCH_LTCUBE "):
            return json.loads(line[len("BENCH_LTCUBE "):])
    return None


def summarize(values):
    values = list(values)
    return {"median": statistics.median(values), "min": min(values),
            "max": max(values), "spread": max(values) - min(values),
            "n": len(values)}


def write_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=2, sort_keys=False) + "\n")
    tmp.replace(path)


# ---------------------------------------------------------------------------
# Keeping the machine awake (WSL hosts and macOS)

# Windows script that holds a power request until its stdin closes.
# ES_CONTINUOUS | ES_SYSTEM_REQUIRED | ES_DISPLAY_REQUIRED: on laptops with
# Modern Standby (S0 low-power idle) the display turning off after idle is
# what starts standby, so ES_SYSTEM_REQUIRED alone isn't enough.
_KEEP_AWAKE_PS1 = r"""
Add-Type -Namespace W -Name P -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint f);'
$r = [W.P]::SetThreadExecutionState([uint32]"0x80000003")
if ($r -eq 0) { "FAILED"; exit 1 }
"HELD"
[void][Console]::In.ReadToEnd()
"""


def is_wsl():
    try:
        return "microsoft" in Path("/proc/version").read_text().lower()
    except OSError:
        return False


@contextlib.contextmanager
def keep_awake(enabled=True):
    """Stop the machine from going to sleep while the block runs.

    On macOS this runs `caffeinate -i -w <this pid>`, which prevents idle
    sleep until this process exits. Closing a laptop's lid still sleeps it.

    Under WSL, a long run freezes whenever Windows goes into standby, even
    with sleep turned off in the power settings (Modern Standby still
    starts when the display turns off). This holds a Windows power request
    through powershell.exe. The request ends when powershell's stdin
    closes, which happens on exit from the block or if this process dies,
    so it is never left behind. The screen stays on; closing the lid or
    choosing Sleep still puts the machine to sleep.

    Yields True if sleep is being prevented and False otherwise (another
    platform, disabled, or the helper unavailable). Never raises.
    """
    proc = None
    held = False
    if enabled and IS_MACOS:
        try:
            proc = subprocess.Popen(["caffeinate", "-i", "-w", str(os.getpid())],
                                    stdin=subprocess.DEVNULL,
                                    stdout=subprocess.DEVNULL,
                                    stderr=subprocess.DEVNULL)
            held = True
            print("keep-awake: caffeinate is preventing idle sleep "
                  "(closing the lid still sleeps a laptop)", flush=True)
        except OSError as exc:
            print(f"WARNING: keep-awake failed, could not start caffeinate: "
                  f"{exc}", file=sys.stderr, flush=True)
    elif enabled and is_wsl():
        exe = shutil.which("powershell.exe") or \
            "/mnt/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe"
        enc = base64.b64encode(_KEEP_AWAKE_PS1.encode("utf-16-le")).decode()
        try:
            proc = subprocess.Popen(
                [exe, "-NoProfile", "-NonInteractive", "-EncodedCommand", enc],
                stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                stderr=subprocess.DEVNULL, text=True, start_new_session=True)
            # Wait for the script to report (or die) before going on.
            for line in proc.stdout:
                if line.strip() in ("HELD", "FAILED"):
                    held = line.strip() == "HELD"
                    break
        except OSError as exc:
            print(f"keep-awake: could not start powershell.exe: {exc}",
                  file=sys.stderr)
        if held:
            print("keep-awake: holding a Windows power request "
                  "(screen stays on)", flush=True)
        else:
            print("WARNING: keep-awake failed; Windows may put the machine "
                  "into standby and freeze this run", file=sys.stderr,
                  flush=True)
    try:
        yield held
    finally:
        if proc is not None:
            try:
                if IS_MACOS:
                    proc.terminate()
                else:
                    proc.stdin.close()
                proc.wait(timeout=30)
            except (OSError, subprocess.TimeoutExpired):
                proc.kill()


def add_keep_awake_arg(parser):
    parser.add_argument("--no-keep-awake", action="store_true",
                        help="don't stop the machine from sleeping during the "
                             "run (under WSL and on macOS it is stopped by "
                             "default; see ltcube_common.keep_awake)")
