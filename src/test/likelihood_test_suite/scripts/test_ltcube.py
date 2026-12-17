"""gtltcube on a fixed slice of the large FT2 file, serial.

See doc/proposals/ltcube-pixel-threading.md (likelihood_test_suite
entries). gtltcube has no Python binding, so it runs as a child process.
The test returns the child's peak RSS (from os.wait4) as
{"child_max_memory": MB}, and the suite adds it to the Memory column.

On Linux a forked child's peak RSS starts at its parent's resident size
at fork time, and survives exec. The suite process can be over 1 GB by
the time this test runs, so gtltcube is started through a small fresh
Python process (LAUNCHER), which reports its child's own peak. The
ltcube_bench harness does the same (_launch.py).

The output is a SHA-256 of each HDU's COSBINS, which must match exactly
(the suite's 1% numeric tolerance would be too loose), plus each HDU's
sum, so a failure shows how large the difference is. The cube's values
are hashed as stored in the file (big-endian float32, row order), so the
hash is the same on every platform for identical contents.
"""

import hashlib
import os
import subprocess
import sys
import tempfile

import numpy as np
from astropy.io import fits

# Measured on gs66-fafnir, 2026-11-19: 151 MB (suite process plus
# gtltcube's peak); time is 75-78 s / scale factor over three runs.
NOMINAL_MEMORY = 151
NOMINAL_TIME = 49

SCFILE = "ft2_weekly_w009-w552_p310.fits"
# Start of FSSC weekly file w286 (ltcube_bench SPEEDUP_SLICE_START), 55 days.
TMIN = 406685155.6320159
TMAX = TMIN + 55 * 86400.0
PARAMS = {"binsz": "1", "dcostheta": "0.025", "phibins": "0",
          "zmin": "0", "zmax": "105"}

# Runs argv[1:] with its stdout sent to stderr, and prints its exit status
# and ru_maxrss to stdout.
LAUNCHER = """
import os, subprocess, sys
proc = subprocess.Popen(sys.argv[1:], stdout=sys.stderr)
_, status, rusage = os.wait4(proc.pid, 0)
print(os.waitstatus_to_exitcode(status), rusage.ru_maxrss)
"""


def run_gtltcube(dirs, nthreads=None):
    """Run gtltcube into a temporary directory and print the digests."""
    with tempfile.TemporaryDirectory(prefix="test_ltcube_") as tmp:
        outfile = os.path.join(tmp, "ltcube.fits")
        cmd = ["gtltcube", f"scfile={dirs['LOCAL_DATA']}{SCFILE}",
               f"outfile={outfile}", f"tmin={TMIN!r}", f"tmax={TMAX!r}"]
        cmd += [f"{k}={v}" for k, v in PARAMS.items()]
        cmd += ["chatter=1", "clobber=yes", "mode=h"]
        if nthreads is not None:
            cmd.append(f"nthreads={nthreads}")

        # Own user pfiles directory: start from the system defaults and
        # don't touch ~/pfiles.
        pfiles = os.environ.get("PFILES", "")
        syspfiles = pfiles.split(";", 1)[1] if ";" in pfiles else os.path.join(
            os.environ["CONDA_PREFIX"], "share", "fermitools", "syspfiles")
        env = dict(os.environ, PFILES=f"{tmp};{syspfiles}")

        # gtltcube's own output (progress, paths) isn't part of the key; it
        # goes to a log that is printed only on failure.
        log = os.path.join(tmp, "gtltcube.log")
        with open(log, "w") as logf:
            launcher = subprocess.run([sys.executable, "-I", "-c", LAUNCHER] + cmd,
                                      env=env, stdout=subprocess.PIPE,
                                      stderr=logf, text=True)
        if launcher.returncode != 0:
            print(open(log).read())
            raise RuntimeError(f"launcher exited with status {launcher.returncode}")
        returncode, maxrss = (int(v) for v in launcher.stdout.split())
        if returncode != 0:
            print(open(log).read())
            raise RuntimeError(f"gtltcube exited with status {returncode}")
        # ru_maxrss is in kB on Linux, bytes on macOS.
        child_max_memory = maxrss / (1024 * 1024 if sys.platform == "darwin" else 1024)

        print(f"gtltcube tmin={TMIN!r} tmax={TMAX!r} "
              + " ".join(f"{k}={v}" for k, v in PARAMS.items()))
        with fits.open(outfile) as hdul:
            for name in ("EXPOSURE", "WEIGHTED_EXPOSURE"):
                cos = np.asarray(hdul[name].data["COSBINS"])
                print(f"{name} shape {list(cos.shape)}")
                print(f"{name} COSBINS sha256:"
                      + hashlib.sha256(np.ascontiguousarray(
                          cos, dtype=">f4").tobytes()).hexdigest())
                print(f"{name} COSBINS sum "
                      f"{float(np.sum(cos, dtype=np.float64)):.17g}")
    return {"child_max_memory": child_max_memory}


def test_ltcube(dirs):
    return run_gtltcube(dirs)
