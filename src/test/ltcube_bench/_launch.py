"""Run one command and report its wall time and rusage as JSON.

  python -I _launch.py OUT.json -- cmd args...

Used by ltcube_common.run_timed. On Linux a forked child's peak RSS
(ru_maxrss) starts at the parent's resident size at fork time, so timing a
tool directly from a harness that has an FT2 file or a cube in memory
inflates the measurement. This launcher starts as a fresh, small process,
so the tool it forks reports its own peak. Only the standard library is
used; run it with -I.
"""

import json
import os
import subprocess
import sys
import time


def main():
    out_path = sys.argv[1]
    if sys.argv[2] != "--":
        raise SystemExit("usage: _launch.py OUT.json -- cmd ...")
    cmd = sys.argv[3:]
    t0 = time.perf_counter()
    proc = subprocess.Popen(cmd)
    _, status, rusage = os.wait4(proc.pid, 0)
    wall = time.perf_counter() - t0
    result = {
        "returncode": os.waitstatus_to_exitcode(status),
        "wall_s": wall,
        "user_s": rusage.ru_utime,
        "sys_s": rusage.ru_stime,
        # KiB on every platform (macOS reports bytes, Linux KiB).
        "maxrss_kb": (rusage.ru_maxrss // 1024 if sys.platform == "darwin"
                      else rusage.ru_maxrss),
    }
    with open(out_path, "w") as f:
        json.dump(result, f)
    return 0


if __name__ == "__main__":
    sys.exit(main())
