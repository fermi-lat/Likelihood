# ltcube threading: results across machines

This is the running record of work order steps 10 and 11 of the
[ltcube pixel threading plan](../../../../doc/proposals/ltcube-pixel-threading.md#work-order):
what each benchmark machine measured, and what the measurements say
about the defaults and the user guidance. Step 11 takes its decisions
from this file.

Each machine has its own directory, named after `hostname -s`, holding
the raw files. This file holds the summary and the conclusions, so add
to it after every machine.

## Adding a machine

1. Follow [TESTING.md](../TESTING.md) (with its Linux notes) or step 10
   of the plan. Read [Setup lessons](#setup-lessons) first.
2. Put the files in `results/<host>/` (see [Files per machine](#files-per-machine)).
3. Run `python ../pool_sweep.py <host>/blocksweep.json > <host>/blocksweep-pooled.txt`.
4. Here: update the [machine table](#machines), add the machine's rows
   to each table under [Findings](#findings), add a [machine section](#per-machine-notes),
   and change the conclusions if the new machine disagrees.
5. Commit `results/` (results and this file together).

## Machines

Step 10 order. "Gold" is the week-286 exactness check (`gold_check.py`).
"Sweep" is `ab_sweep.py run --tag blocksweep`.

| # | Machine | Directory | Date | Gold | Sweep | Status |
|---|---|---|---|---|---|---|
| dev | i7-11800H, 8 cores, 45 W, WSL | [gs66-fafnir](gs66-fafnir/) | 2026-11 | gold source | `sweep2`, `sweep3`, `schedcheck`, `reconf-ab` | development machine; see the plan's step 7–9 |
| 1 | Core Ultra 7 165U, 2P+8E+2LP-E, 15 W, WSL | [CS-D-3003133](CS-D-3003133/) | 2026-12-03 | pass (0) | done: 1/8/12/14 threads, 3 schedules | done |
| 2 | i7-10750H, 6 cores, 256 KB L2, WSL | | | | | next |
| 3 | Ryzen 7 3700X, 8 cores, native Ubuntu | | | | | |
| 4 | i5-8250U, 4 cores, 6 MB L3, WSL | | | | | only if 2 suggests a smaller block |
| 5 | i9-14900KF, 8P+16E, WSL | | | | | only if a default that uses every core is wanted |
| 6 | i9 9th/10th gen | | | | | probably not needed |
| M | Apple M4 (external tester) | | | | | in parallel, via TESTING.md |

## Findings

All times are `LikeExposure::load()` medians from `ab_sweep.py` at the
default `--fraction 6` (each configuration's speed-up slice / 6, the same
FT2 rows on every machine), 3 rounds unless noted. "current" is the
committed Stage 2 code; "noomp" the serial code before threading;
"stage1" the per-row parallel loop.

### 1. Exactness

Threaded cubes must be bit-identical to the 1-thread cube from the same
build; on x86-64 Linux, also to the gold standard.

| Machine | Threads checked | Threaded = 1-thread | = gold | Exit |
|---|---|---|---|---|
| 1 (165U) | 1, 2, 8, 14 | all 6 configurations | identical | 0 |

### 2. Block size (`s_blockSize`, now 2048)

Time relative to the best block size, geometric mean over the four
configurations (`pool_sweep.py`). 1.000 is best; differences under about
5% are inside the run-to-run noise at high thread counts.

| Machine | 1 thread: 1024 / 2048 / 4096 / 8192 | threaded, pooled: 1024 / 2048 / 4096 / 8192 |
|---|---|---|
| dev (11800H) | flat 1024–4096 (`sweep2`); 2048 vs 4096 within 1% (`sweep3`) | flat 1024–4096; 8192+ 3–9% slower at 8 threads (L2 1.25 MB) |
| 1 (165U) | 1.030 / **1.006** / 1.043 / 1.027 | 1.086 / 1.061 / **1.036** / 1.052 |

**So far:** 2048 holds. On the 165U it is the best serial size, and the
threaded preference for 4096 (2.5% better) is inside the noise. The
256 KB-L2 machines (2, 4) are the real test.

### 3. Loop schedule

Time relative to `static` at the same configuration, thread count and
block size: geometric mean over 16 cells (4 configurations × 4 blocks),
and how many cells beat static.

| Machine | Threads | dynamic,64 | guided |
|---|---|---|---|
| dev (11800H) | 8 (`schedcheck`, block 2048, 4 rounds) | b1_p0 −8%, b1_p10 0% | b1_p0 −7%, b1_p10 +2% |
| 1 (165U) | 8 | 0.952 (14/16) | 0.939 (16/16) |
| 1 (165U) | 12 | 0.943 (14/16) | 0.983 (10/16) |
| 1 (165U) | 14 | 0.956 (13/16) | 0.970 (9/16) |

**So far:** `dynamic,64` is 4–6% faster than static at every thread
count on the hybrid 165U and not slower on the dev machine, which keeps
it the front-runner for the compiled-in schedule. `guided` is as good at
8 threads but less consistent above. Neither machine wants a
different schedule from the other, so a user-facing schedule parameter
isn't justified yet.

### 4. Thread scaling

Best block size and schedule. Speed-up over `current` at 1 thread, and
over `noomp` in brackets.

| Machine | Config | current t1 | 8 threads | 12 threads | 14 threads |
|---|---|---|---|---|---|
| 1 (165U) | b1_p0_z180 | 29.2 s | 3.4× (9.2×) | 3.7× (10.1×) | 3.8× (10.5×) |
| 1 (165U) | b1_p10_z180 | 15.1 s | 3.1× (10.7×) | 3.5× (12.4×) | 3.5× (12.2×) |
| 1 (165U) | b0.5_p0_z180 | 15.5 s | 3.4× (10.8×) | 3.9× (12.4×) | 4.0× (12.7×) |
| 1 (165U) | b0.5_p10_z180 | 13.7 s | 3.1× (9.7×) | 3.5× (11.1×) | 3.5× (11.2×) |

Same cases on both machines (block 2048, static; dev from `reconf-ab`,
which was the Stage 2 code of 2026-11-23):

| Config | noomp t1: dev / 165U | current t1: dev / 165U | current t8: dev / 165U |
|---|---|---|---|
| b1_p0_z180 | 55.3 / 80.1 s | 38.2 / 29.7 s | 8.0 / 10.3 s |
| b1_p10_z180 | 49.9 / 52.9 s | 18.9 / 15.1 s | 3.2 / 5.5 s |
| b0.5_p0_z180 | 49.6 / 49.6 s | 19.9 / 15.6 s | 3.7 / 4.9 s |
| b0.5_p10_z180 | 51.6 / 43.5 s | 17.3 / 13.7 s | 3.3 / 5.0 s |

**So far:**
- One thread: the 165U P-core runs `current` about 20% faster than the
  11800H (its 2 MB L2 against 1.25 MB suits the blocked loop), while the
  old serial code is no faster.
- 8 threads: the 165U is 1.3–1.7× slower. Six of its eight threads run
  on E-cores, all inside a 15 W budget.
- Beyond 8 threads the 165U gains only 10–20%: 12 threads (one per core)
  is as fast as 14 and steadier. Asking for every logical CPU buys
  nothing on a low-power hybrid laptop.
- Guidance material: on a 15 W hybrid laptop expect about 3.5× over one
  thread and about 11–12× over the pre-threading release, whatever the
  core count suggests.

### 5. Stage 1 at high thread counts

The per-row parallel loop (`stage1`, opening one OpenMP region per FT2
row) collapses on the 165U above 8 threads. The blocked loop (`current`)
never does.

| Config (intervals) | noomp t1 | stage1 t8 | stage1 t12 | stage1 t14 |
|---|---|---|---|---|
| b1_p0_z180 (89,518) | 80.1 s | 30.2 s | 132.5 s (43–218) | **1,635 s** |
| b1_p10_z180 (10,800) | 52.9 s | 24.4 s | 24.7 s (22–59) | 192.0 s |
| b0.5_p0_z180 (11,755) | 49.6 s | 20.1 s | 27.4 s (24–96) | 228.6 s |
| b0.5_p10_z180 (2,452) | 43.5 s | 19.7 s | 19.9 s (20–37) | 59.1 s |

The cost grows with the number of rows, so it is a per-region cost:
with every vCPU busy, threads wait at each region's barrier for one that
Windows has descheduled or put on a slow core (the b1_p0 t14 runs used
about 14 CPU-seconds per wall-second, so they were spinning, not
idle). Whether this is WSL, the hybrid cores or both, other machines
will tell; the dev machine never ran above 8 threads. Stage 1 is not
shipped, but the lesson applies to any other tool's threading: put a
parallel region around a large piece of work, not around each row.

### 6. Noise

| Machine | Background (Linux side) | Spread max/min, median (worst): t1 / t8 / t12 / t14 |
|---|---|---|
| 1 (165U) | median 0.01, max 0.35 cores; Windows idle (everything closed, machine left alone) | 1.08 (1.25) / 1.10 (1.50) / 1.24 (1.60) / 1.18 (1.89) |

On the 165U the spread above 8 threads is the machine's own behaviour
(Windows placing vCPUs on P, E and LP-E cores, and the 15 W limit), not
other load. Compare cases there only through the pooled tables.

## Per-machine notes

### dev: gs66-fafnir (i7-11800H)

The development machine; its results are in the plan's work order
(steps 1–9) and the files are listed there. It produced the gold cubes
and chose block 2048 (`sweep2`, `sweep3`) and the schedule candidates
(`schedcheck`).

### 1: CS-D-3003133 (Core Ultra 7 165U)

Dell Latitude 7450, 32 GB, Windows 11, WSL 2 (15 GB, 14 vCPUs), gcc 13.3.
Details in [notes.txt](CS-D-3003133/notes.txt).

- Gold check: `--threads 1 2 8 14`, exit 0, about 4 minutes
  ([w286-check.txt](CS-D-3003133/w286-check.txt)).
- Trial: `ab_sweep.py build` about 70 s (reuses the build tree), one
  round at 1/60 in 51 s ([trial.txt](CS-D-3003133/trial.txt)).
- Sweep: `--threads 1 8 12 14 --schedules static dynamic,64 guided`,
  540 runs, 3 h 34 min, of which stage1 at 14 threads took about 80 min
  ([blocksweep.txt](CS-D-3003133/blocksweep.txt),
  [blocksweep-pooled.txt](CS-D-3003133/blocksweep-pooled.txt)).

## Setup lessons

Things that went wrong or needed a choice on a machine, so the next one
gets them right first time.

- **Line endings (WSL).** With `core.autocrlf=true` in `~/.gitconfig`
  (common when the same account uses Git on Windows), checking out
  `ltcube-threading` writes CRLF files: `recipe/activate.sh` then fails
  part-way (`CALDB` stays unset, `test_Likelihood` aborts on
  `alias_config.fits`) and `gtltcube.par` is installed with CRs. Check
  `git config --get core.autocrlf` before cloning; if it is `true`,
  clone with `git -c core.autocrlf=false clone ...` and set
  `git config core.autocrlf false` in the umbrella and every submodule
  (`git submodule foreach --recursive`).
- **Thread counts under WSL.** Hyper-V shows WSL vCPUs as SMT pairs
  ("7 cores × 2 threads" on the 165U), so `physical_cores()` and the
  default thread lists of `gold_check.py` and `ab_sweep.py` are wrong.
  Look up the real layout on the Windows side
  (`powershell.exe "Get-CimInstance Win32_Processor | fl NumberOfCores,NumberOfLogicalProcessors"`),
  record it in `notes.txt`, and pass `--threads` explicitly: include 1,
  8 (to compare with the dev machine), the core count, and the
  logical-CPU count if different.
- **`conda env create -n fermidev -f ...`** uses the `-n` name (conda
  24.11), not the name in the yml.
- **Times on Linux** were well under TESTING.md's Mac estimates: gold
  check about 4 minutes, trial about 2. Budget the sweep at about 30 s
  per run on a laptop (540 runs for 4 thread counts and 3 schedules),
  plus however long stage1 takes at high thread counts.

## Files per machine

| File | From |
|---|---|
| `lscpu.txt` | `lscpu` (macOS: `sw_vers; sysctl hw machdep.cpu`) |
| `notes.txt` | by hand: real CPU layout if the OS misreports it, environment, anything unusual |
| `w286.json`, `w286-check.json`, `w286-check.txt` | `gold_check.py` |
| `trial.json`, `trial.log`, `trial.txt`, `trial-build.log` | the short trial (TESTING.md step 9) |
| `blocksweep.json`, `blocksweep.log`, `blocksweep.txt` | the sweep and its `report` |
| `blocksweep-pooled.txt` | `pool_sweep.py` |
