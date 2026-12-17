# gtltcube benchmark harness

Tools for the [ltcube pixel threading plan](../../../doc/proposals/ltcube-pixel-threading.md#implementation-plan).
They don't change any library code.

Everything runs in the active conda environment. For the development
build: `conda activate fermidev`, then `source recipe/activate.sh` from
the top of the ScienceTools checkout. To get results for another version,
switch environments and run the same scripts again. You need `numpy` and
`astropy`. The scripts run on Linux (including WSL) and macOS.

**Testing on another machine:** follow [TESTING.md](TESTING.md). It is
written for someone new to the Fermitools, starting from a clean Mac or
Linux machine.

The default input is
`$CONDA_PREFIX/share/fermitools/data/Likelihood/outref/ft2_weekly_w009-w552_p310.fits`.
It is the LAT data server's spacecraft file for MET 239557417–568167908,
and its manifest sits next to it. `merge_ft2.py` can rebuild it from the
FSSC weekly files. Don't use `ft2_10years_reduced.fits`: it has no
`RA_ZENITH`/`DEC_ZENITH` columns, and `gtltcube` needs them.

| File | Purpose |
|------|---------|
| `cost_check.py` | Work order step 1. Measures the FT2 row count, the per-row `load()` cost of each configuration and the fixed costs. From these it proposes the timing-set and test-suite slices and says whether a pre-cut FT2 file is needed. |
| `run_ltcube_matrix.py` | Runs `gtltcube` (or `bench_ltcube` with `--runner bench`) over the `binsz` × `phibins` × `zmax` matrix, 3 timed repeats each. Writes a cube, a manifest and logs for each configuration, and a results JSON. `--no-timing --jobs N` produces the gold-standard cubes in parallel. `--slices speedup` gives each configuration its own fixed speed-up benchmark slice (about 5 minutes serial). |
| `compare_ltcubes.py` | Exact comparison of two cubes, with exit status 0 if they are identical and 1 if not. `--data-only` compares against `bench_ltcube` output, which has no GTI and no `ZENMAX`/`ZENMIN`. `--digest` prints the per-HDU `COSBINS` SHA-256 and sum. |
| `compare_runs.py` | Compares a results JSON with a baseline one, configuration by configuration: peak RSS (flagged if it grows by more than 1 MB), wall time (flagged if a serial run is slower than the baseline by more than the baseline's spread; threaded runs show their speed-up) and output digests. Exit status 0 if nothing is flagged, 1 otherwise. Run it at every step. |
| `ab_sweep.py` | Interleaved A/B timing of several builds on one machine: `build` saves `bench_ltcube` and `libLikelihood.so` for the working tree, Stage 1 and Stage 1 without OpenMP; `run` times every (build, threads, block size) case in shuffled rounds; `report` summarizes. Use it to judge differences of a few percent, and for the block-size sweep on other machines. See [Comparing builds](#comparing-builds-ab_sweeppy). |
| `gold_check.py` | One-command exactness check: runs `gtltcube` on one FT2 file at several thread counts, requires every threaded cube to be bit-identical to the 1-thread cube, and compares the 1-thread cubes with the gold standard (`--gold`): identical required on x86-64 Linux, reported elsewhere. Exit status 0 pass, 1 fail, 2 error, 3 threads OK but differs from gold on another CPU. |
| `pool_sweep.py` | Pools an `ab_sweep.py` results JSON across configurations: block size and schedule relative to the best, thread scaling, run-to-run spread. Its output is what [`results/README.md`](results/README.md) compares between machines. |
| `TESTING.md` | Step-by-step instructions for a tester on another machine (macOS on Apple silicon, or Linux): build, gold check, trial run, block-size and schedule sweep, what to send back. |
| `merge_ft2.py` | Rebuilds the default input from FSSC weekly FT2 files. It copies the `SC_DATA` rows byte for byte, as `ftmerge` does, and writes a manifest with each input's SHA-256. |
| `ltcube_common.py` | Shared helpers. |
| `_launch.py` | Runs each tool as a fresh small process, so its peak memory isn't inflated by the harness's own memory. |
| `../bench_ltcube.cxx` | C++ driver that mirrors `gtltcube` and times the FT2 read, `LikeExposure::load` and `writeFile` separately. It is built as the `bench_ltcube` target but not installed. The scripts look for it with `--bench-exe`, then `$BENCH_LTCUBE`, then `PATH`, then `<checkout>/RelWithDebInfo/Likelihood/` and the other usual build directories. |

Timed runs go one at a time, on an otherwise idle machine. Each run uses
its own empty user `PFILES` directory, so it starts from the system
parameter defaults and doesn't touch `~/pfiles`.

Under WSL, `run_ltcube_matrix.py` and `cost_check.py` stop Windows from
going into standby while they run. A laptop with Modern Standby goes into
standby when the display turns off after idle, even if sleep is turned
off, and that freezes the WSL VM: one weekend run got about 2 hours of
CPU in 63 hours. The scripts hold a Windows power request through
`powershell.exe` (`ltcube_common.keep_awake`), which keeps the screen on.
The request ends when the script exits or dies. Closing the lid or
choosing Sleep still puts the machine to sleep. `--no-keep-awake` turns
this off. The results JSON records whether the request was held
(`environment.keep_awake`).

## Where things go

- **Timing logs:** `results/<host>/`, which is committed. Each machine
  gets its own directory.
- **Findings across machines:** [`results/README.md`](results/README.md),
  updated after every machine. Work order step 11 decides from it.
- **Gold-standard cubes and manifests:** the `outref` directory above.
  List each one in
  [`../likelihood_test_suite/outref-additions.md`](../likelihood_test_suite/outref-additions.md).
- **Other cubes:** wherever `--outdir` points. The 0.5° φ cubes are about
  690 MB each.

## Comparing builds (`ab_sweep.py`)

Sequential runs on the development laptop drift by up to ±5%, so two
builds timed one after the other can't be compared at the few-percent
level. `ab_sweep.py` builds each variant once and then runs all the cases
in shuffled order, round after round, so drift hits every variant alike.
It times `load()` on 1/6 of each configuration's speed-up slice by
default.

```
ab_sweep.py build                       # noomp, stage1, current into ~/ltcube_ab
ab_sweep.py run --tag blocksweep        # results/<host>/blocksweep.json
ab_sweep.py report results/<host>/blocksweep.json
```

- `build` swaps the files that differ from the Stage 1 commits into the
  checkout, builds `bench_ltcube`, and puts them back, checking that
  `git diff` is unchanged. You don't need to commit or stash first. It leaves the
  build tree built from the working tree.
- `run` defaults to 1 thread and the physical core count, and block sizes
  1024, 2048, 4096 and 8192 for builds that take `blocksize=`. The
  results JSON is rewritten after every run: if the machine crashes or
  WSL restarts, run the same command with `--resume`. Output cubes are
  deleted after each run.
- `--schedules static dynamic,64 guided` also times the threaded cases
  with each OpenMP loop schedule, through `MAP_TOOLS_EXPOSURE_SCHEDULE`.
  Only Stage 2 builds from before step 11 read that variable (unset
  means `static`); since step 11 the schedule is compiled in
  (`dynamic,64` in `fill_block`), and threaded runs of builds that don't
  read the variable are recorded with schedule `built-in`. The schedule
  can't change the output.
- Each run records `background_cores`: the CPU used by everything else
  during the run (machine busy time from `/proc/stat` minus the run's own
  CPU time). `report` leaves out runs above `--busy` cores (default 0.5)
  and marks them `*`. Under WSL, `/proc/stat` covers only the Linux VM,
  so load from Windows programs isn't seen; close what you can there.
- Don't rebuild while `run` is going. The saved binaries still load the
  other libraries (healpix, astro, tip, ...) from the build tree.
- Set up the environment fully first (`conda activate fermidev`, then
  `source recipe/activate.sh`); `run` stops if `CALDB` isn't set.

### On another machine

[TESTING.md](TESTING.md) has the full procedure. In short: clone
ScienceTools' `ltcube-threading` branch with its submodules, build it in
a `fermidev` environment, run `gold_check.py`, then the three commands
above. Each machine's results go in its own `results/<host>/`.

The ten-year FT2 file isn't needed for the default `--fraction 6`: the
longest slice is then 37 days from the start of week 286, so FSSC weekly
files w286–w291 merged with `merge_ft2.py` are enough. Pass the merged
file with `--scfile`. Its rows are byte-identical to the same rows of
the ten-year file.

For the week-286 bit-identity check on another CPU, copy the gold-standard
cubes (`outref/ltcube_w286/`, apart from the large b0.5_p10 ones if
space is short) and the week-286 FT2 file, and run `gold_check.py
--scfile <w286 FT2> --gold <gold dir> --outdir <scratch> [--skip-large]`.

On macOS: the scripts use `.dylib` and `DYLD_LIBRARY_PATH` where Linux
uses `.so` and `LD_LIBRARY_PATH`, read the background load from the Mach
host statistics instead of `/proc/stat`, convert `ru_maxrss` (bytes on
macOS, KiB on Linux), and keep the Mac awake with `caffeinate`. On Apple
silicon the default thread counts also include the performance-core
count (`hw.perflevel0.physicalcpu`). This has been checked on Linux only
so far; the first Mac run is the test.

