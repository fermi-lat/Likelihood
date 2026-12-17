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
| 2 | i7-10750H, 6 cores, 256 KB L2, WSL | [Lossend](Lossend/) | 2026-12-04 | threads pass; gold differs in 2 of 6 (glibc 2.31, see below) | done: 1/6/8/12 threads, 2 schedules (rerun after a harness fix) | done |
| 3 | Ryzen 7 3700X, 8 cores / 16 threads, native Ubuntu 24.04 | [triad](triad/) | 2026-12-14, step 11 rerun 2026-12-15 | pass (identical, to 16 threads) | done: 1/8 threads, static only; step 11: 1/8/16 threads, compiled-in `dynamic,64` | done |
| 4 | i5-8250U, 4 cores, 6 MB L3, WSL | | | | | skipped: machine 2 didn't want a smaller block |
| 5 | i9-14900KF, 8P+16E, WSL | | | | | skipped: `nthreads` stays 1 by default |
| 6 | i9 9th/10th gen | | | | | skipped: same design as machine 2 |
| M1 | Apple M4 Pro, 8P+4E, 24 GB, macOS 26.7.3 (external tester) | [Jims-MacBook-Pro](Jims-MacBook-Pro/) | 2026-12-11 | threads pass; gold differs in 4 of 6 (arm64, see below) | done: 1/8/12 threads, 3 schedules | done |
| M2 | Apple M4 Pro, 8P+4E, 48 GB, macOS 26.7.3 (external tester) | [gs66-glcorps](gs66-glcorps/) | 2026-12-14 | as M1, bit for bit | done: 1/8/12 threads, 3 schedules | done |

## Conclusions for step 11

Step 10 is complete (2026-12-14): the dev machine, machines 1–3 and two
Apple M4 Pro Macs, covering Intel (hybrid and not), AMD and Apple
silicon, WSL, native Linux and macOS, gcc and clang. They agree, so
machines 4–6 aren't needed. The tables under [Findings](#findings) hold
the evidence.

**Output.** On every machine and at every thread count, the threaded
cube is bit-identical to the 1-thread cube. Against the gold cubes:
identical wherever glibc is 2.39 on x86-64 (dev, 1, 3; Intel and AMD,
WSL and native). Machine 2 (glibc 2.31) differs in 8 bins, as does the
unthreaded 2.5.3 release there, so the platform causes it. The Macs
(arm64, clang) differ in a few hundred bins, and the release gives the
same cubes there too. So on every machine that differs from gold, the
platform is the cause. Threading never changes the result.

**Defaults.**
- **Block size: keep 2048.** It is the best single-thread size on
  average (1.007 of the best, worst 1.014 on any machine). Threaded,
  4096 is 1.2% better on average, inside the run-to-run noise at high
  thread counts, and 4.3% worse serially on the 165U. No machine gains
  more than about 3% from another size, so **no block-size parameter**.
- **Schedule: compile in `schedule(dynamic,64)` and drop
  `MAP_TOOLS_EXPOSURE_SCHEDULE`.** It was faster than static on every
  machine where both were run (by 1–12%: 4–10% on the 165U and 10750H,
  10–12% on the 3700X) and
  never slower on average; dropping the runtime selection removes its own cost
  (up to about 6%, step 7) as well. `guided` is no better outside the
  noise, and no machine wants a different schedule, so **no schedule
  parameter**. Checked on machine 3 with the step-11 build (2026-12-15):
  static is 14% slower than `dynamic,64` at 8 threads and 11% at 16
  (27% on b1_p0 at 8), the largest gap measured, and the compiled-in
  schedule is as fast as the runtime `dynamic,64` (geometric mean 1.000
  at 8 threads, 1.008 at 16) with identical cubes.
- **`nthreads` stays 1 by default**, per the plan; the guidance below
  says what to set.

**Guidance for users** (speed-up of `LikeExposure::load()` over one
thread of the new code; over the pre-threading serial code, `noomp`,
in brackets):

| Machine class | Measured on | Threads | Speed-up |
|---|---|---|---|
| Apple silicon laptop, 12 cores (8P+4E) | M4 Pro | 12 (all cores) | 8.6–8.9× (12–29×) |
| Desktop, 8 cores + SMT | Ryzen 7 3700X, native Linux | 16 (all logical CPUs) | 9.5–10.8× (12–21×) |
| Laptop, 8 cores, 45 W | i7-11800H, WSL | 8 | 4.8–5.9× |
| Laptop, 6 cores + SMT | i7-10750H, WSL | 12 (all logical CPUs) | 5.0–5.4× (8–15×) |
| Laptop, 15 W hybrid (2P+8E+2LP) | Core Ultra 7 165U, WSL | 12 (one per core) | 3.5–3.9× (10–12×) |

- Ask for as many threads as the machine has cores, counting P- and
  E-cores: on both hybrid machines every core beat 8 threads (+20% on
  the M4 Pro, +10–20% on the 165U).
- SMT threads beyond the core count help on machines whose cores are
  all the same type: +25% on the 10750H, +35% on the 3700X (16 against
  8 threads). On the hybrid 165U (SMT on its 2 P-cores only) they add
  nothing. They never made the blocked loop slower, so on your own
  machine every logical CPU (`nthreads=0`) was fastest or tied on
  every machine where it was run (the dev machine wasn't run above 8).
- Low-power laptops scale less than their core count suggests (15 W:
  about 3.5× on 12 cores); Apple silicon scales nearly linearly on its
  P-cores.
- On shared machines (batch nodes, servers) use only the cores you were
  given.
- Results are identical whatever the thread count, so the setting only
  affects speed.
- Even at 1 thread, the new code is 1.25–3.5× faster than `noomp`; the
  gain is smallest for 1° bins without phi binning (`b1_p0`).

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
| 2 (10750H) | 1, 2, 6, 8, 12 | all 6 configurations | 4 identical; b1_p10_z180 and b1_p10_z105 differ in 8 bins | 1 |
| 3 (3700X) | 1, 2, 4, 8; step 11: 1, 2, 4, 8, 16 | all 6 configurations | identical | 0 |
| M1, M2 (M4 Pro) | 1, 2, 4, 8, 12 | all 6 configurations | b0.5 identical; b1_p10_z180/z105 differ in 808/702 bins (max rel 1); b1_p0_z180/z105 in 1 bin (max rel 0.0024) | arm64: expected, reported as "Threads OK" |

On machine 2 the 2.5.3 release, which has no threading code, gives the
same 8 bins, bit for bit the same cube as the threaded build. On the dev
machine the release matches the gold cubes. So the difference comes from
the platform, not the threading. The likely cause is glibc: machine 2
runs Ubuntu 20.04 with glibc 2.31, while the gold cubes and machine 1
have 2.39. One 30 s interval lands in the neighbouring phi bin, and only
the `phibins=10` configurations are affected. This isn't yet confirmed
by running the same build under glibc 2.39. The check's rule "x86-64
Linux must match gold" therefore needs the same glibc too. Comparing
against the release on the same machine is the more robust check.

On the two M4 Pro Macs every threaded cube equals the 1-thread cube,
and the two Macs give the same cubes, differing from gold in the same
bins. Four configurations differ from gold: in both `b1_p10`
configurations whole intervals land in a neighbouring bin (max rel 1),
the same pattern as on machine 2 but about 100 times as often, and in
both `b1_p0` configurations one bin differs by 0.24%, which no Linux
machine showed. The 2.5.3 release, run on M2 on 2026-12-15, gives cubes
identical to the threaded build's in all six configurations
(`compare_runs.py` against M1's `w286.json`), so the difference comes
from the platform, not the threading. The likely mechanism is that
clang fuses multiply-adds by default on arm64, which changes rounding
at bin edges; that part hasn't been tested.

Machine 3 (AMD, native Linux, glibc 2.39) matches gold bit for bit in
all six configurations. So with glibc 2.39 the cubes are the same on
Intel and AMD, under WSL and natively; that leaves glibc as the only
difference on machine 2.

### 2. Block size (`s_blockSize`, now 2048)

Time relative to the best block size, geometric mean over the four
configurations (`pool_sweep.py`). 1.000 is best; differences under about
5% are inside the run-to-run noise at high thread counts.

| Machine | 1 thread: 1024 / 2048 / 4096 / 8192 | threaded, pooled: 1024 / 2048 / 4096 / 8192 |
|---|---|---|
| dev (11800H) | flat 1024–4096 (`sweep2`); 2048 vs 4096 within 1% (`sweep3`) | flat 1024–4096; 8192+ 3–9% slower at 8 threads (L2 1.25 MB) |
| 1 (165U) | 1.030 / **1.006** / 1.043 / 1.027 | 1.086 / 1.061 / **1.036** / 1.052 |
| 2 (10750H) | **1.011** / 1.014 / 1.019 / 1.021 | 1.030 / 1.037 / 1.030 / **1.024** |
| M1 (M4 Pro) | 1.007 / 1.002 / 1.002 / **1.001** | 1.019 / 1.022 / **1.010** / 1.014 |
| M2 (M4 Pro) | 1.008 / 1.002 / **1.000** / 1.001 | 1.030 / 1.024 / 1.019 / **1.016** |
| 3 (3700X) | **1.005** / 1.013 / 1.010 / 1.011 | 8 threads: 1.045 / 1.024 / 1.009 / **1.005** |
| 3 (3700X), step 11 | 1.005 / **1.004** / 1.010 / 1.006 | 8 and 16 threads, `dynamic,64`: 1.009 / 1.012 / 1.011 / **1.004** |
| geometric mean, machines 1–3 and M | 1.012 / **1.007** / 1.015 / 1.012 | 1.042 / 1.033 / **1.021** / 1.022 |

**So far:** 2048 holds. On the 165U it is the best serial size, and the
threaded preference for 4096 (2.5% better) is inside the noise. On the
10750H (256 KB L2) every size is within about 2% of the best at 1 thread
and 4% pooled over the threaded cases, including at 12 threads where two hyperthreads share each
L2. A smaller block doesn't win, so machine 4 (i5-8250U), which was only
needed if machine 2 suggested a smaller block, can be skipped. The M4
Pro (16 MB L2 per P-core cluster) is flat: every size within 0.2% at
1 thread and 3% pooled. The 3700X (512 KB L2 per core) is within 1.3%
at 1 thread and 2.4% at 8 threads; with the step-11 build
(`dynamic,64`, up to 16 threads, two threads per L2) every size is
within 1.5%. The geometric-mean row uses the step-10 sweeps.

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
| 2 (10750H) | 6 | 0.901 (16/16) | not run |
| 2 (10750H) | 8 | 0.919 (15/16) | not run |
| 2 (10750H) | 12 | 0.962 (10/16) | not run |
| M1 (M4 Pro) | 8 | 0.986 (10/16) | 0.980 (14/16) |
| M1 (M4 Pro) | 12 | 0.956 (16/16) | 0.949 (16/16) |
| M2 (M4 Pro) | 8 | 0.978 (12/16) | 0.965 (12/16) |
| M2 (M4 Pro) | 12 | 0.965 (14/16) | 0.945 (14/16) |
| 3 (3700X), step 11 A/B | 8 | 0.879 (4/4; static 1.138×) | not run |
| 3 (3700X), step 11 A/B | 16 | 0.899 (4/4; static 1.112×) | not run |

**So far:** `dynamic,64` is 4–6% faster than static at every thread
count on the hybrid 165U, 4–10% faster on the 10750H, whose cores are all
the same type (10% at 6 threads, 4% at 12, where hyperthreads share cores),
1–4% faster on the M4 Pro (most at 12 threads, where the E-cores join),
and not slower on the dev machine. Machine 3 ran `static` only in
step 10; its rows come from the step-11 A/B (`step11-ab.txt`: block
2048, 4 configurations, 5 interleaved rounds, the previous build with
the runtime schedule against the compiled-in one), where `dynamic,64`
wins by 10–12%, 27% on b1_p0 at 8 threads, the most of any machine. The 10750H gains even at
6 threads, one per core, so static's loss comes from uneven work between
blocks, not only from unequal cores. That makes it the clear choice for
the compiled-in schedule. `guided` is as good at
8 threads but less consistent above on the 165U; on the M4 Pro it is
1–2% ahead of `dynamic,64` at 12 threads, inside the noise. No machine
wants a different schedule from the others, so a user-facing schedule
parameter isn't justified.

### 4. Thread scaling

Best block size and schedule. Speed-up over `current` at 1 thread, and
over `noomp` in brackets.

| Machine | Config | current t1 | 8 threads | 12 threads | 14 threads |
|---|---|---|---|---|---|
| 1 (165U) | b1_p0_z180 | 29.2 s | 3.4× (9.2×) | 3.7× (10.1×) | 3.8× (10.5×) |
| 1 (165U) | b1_p10_z180 | 15.1 s | 3.1× (10.7×) | 3.5× (12.4×) | 3.5× (12.2×) |
| 1 (165U) | b0.5_p0_z180 | 15.5 s | 3.4× (10.8×) | 3.9× (12.4×) | 4.0× (12.7×) |
| 1 (165U) | b0.5_p10_z180 | 13.7 s | 3.1× (9.7×) | 3.5× (11.1×) | 3.5× (11.2×) |

Machine 2 (10750H), `dynamic,64`, best block; 6 threads is one per core:

| Config | current t1 | 6 threads | 8 threads | 12 threads |
|---|---|---|---|---|
| b1_p0_z180 | 51.4 s | 4.1× (6.6×) | 4.4× (7.1×) | 5.0× (8.0×) |
| b1_p10_z180 | 25.5 s | 4.1× (10.4×) | 4.6× (11.6×) | 5.3× (13.3×) |
| b0.5_p0_z180 | 27.4 s | 4.1× (10.2×) | 4.6× (11.5×) | 5.0× (12.5×) |
| b0.5_p10_z180 | 23.1 s | 3.9× (11.2×) | 4.6× (13.0×) | 5.4× (15.3×) |

M4 Pro (M1, `dynamic,64`, best block; M2 within 1–4%); 8 threads is one
per P-core, 12 adds the 4 E-cores:

| Config | noomp t1 | current t1 | 8 threads | 12 threads |
|---|---|---|---|---|
| b1_p0_z180 | 28.1 s | 21.2 s | 7.3× (9.6×) | 8.9× (11.7×) |
| b1_p10_z180 | 18.5 s | 7.9 s | 7.5× (17.6×) | 8.6× (20.3×) |
| b0.5_p0_z180 | 25.6 s | 11.2 s | 7.2× (16.5×) | 8.7× (20.1×) |
| b0.5_p10_z180 | 23.4 s | 7.1 s | 7.7× (25.4×) | 8.9× (29.3×) |

Ryzen 7 3700X (machine 3, step 10: `static`, best block), native
Linux; 8 threads is one per core (16 wasn't run):

| Config | noomp t1 | current t1 | 8 threads |
|---|---|---|---|
| b1_p0_z180 | 67.6 s | 54.3 s | 5.7× (7.1×) |
| b1_p10_z180 | 46.8 s | 24.3 s | 6.4× (12.4×) |
| b0.5_p0_z180 | 50.3 s | 29.1 s | 6.6× (11.4×) |
| b0.5_p10_z180 | 45.4 s | 22.1 s | 6.6× (13.5×) |

The same machine with the step-11 build (`step11-sweep`, compiled-in
`dynamic,64`, best block); 16 threads is every logical CPU:

| Config | noomp t1 | current t1 | 8 threads | 16 threads |
|---|---|---|---|---|
| b1_p0_z180 | 69.7 s | 55.6 s | 7.5× (9.3×) | 9.5× (11.9×) |
| b1_p10_z180 | 48.6 s | 25.2 s | 7.5× (14.5×) | 10.5× (20.3×) |
| b0.5_p0_z180 | 51.6 s | 29.3 s | 7.5× (13.2×) | 9.6× (16.9×) |
| b0.5_p10_z180 | 45.4 s | 23.0 s | 7.5× (14.7×) | 10.8× (21.3×) |

Same cases on both machines (block 2048, static; dev from `reconf-ab`,
which was the Stage 2 code of 2026-11-23):

| Config | noomp t1: dev / 165U / 10750H | current t1: dev / 165U / 10750H | current t8: dev / 165U / 10750H |
|---|---|---|---|
| b1_p0_z180 | 55.3 / 80.1 / 82.4 s | 38.2 / 29.7 / 52.1 s | 8.0 / 10.3 / 13.8 s |
| b1_p10_z180 | 49.9 / 52.9 / 64.6 s | 18.9 / 15.1 / 26.2 s | 3.2 / 5.5 / 6.0 s |
| b0.5_p0_z180 | 49.6 / 49.6 / 68.4 s | 19.9 / 15.6 / 27.6 s | 3.7 / 4.9 / 6.9 s |
| b0.5_p10_z180 | 51.6 / 43.5 / 65.5 s | 17.3 / 13.7 / 23.3 s | 3.3 / 5.0 / 5.4 s |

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
- 10750H: 6 threads (one per core) gives about 4×. Hyperthreading (12
  threads) adds about 25% more, for about 5×; 12 threads is the fastest
  setting here.
- 10750H, one thread: the blocked loop is 1.6× (b1_p0) to 2.8× faster
  than `noomp`, close to the dev machine (1.4–3.0×) and a little below
  the 165U (2.7–3.5×). Both codes are slower per core here: `current`
  takes about 1.7× the 165U's time, `noomp` 1.0–1.5×. The full tool
  agrees: b1_p10_z180 on week 286 takes 48.5 s here at 1 thread, 26.8 s
  on the 165U. With threads the 10750H gets 7–8× over `noomp` on b1_p0
  and 12–15× on the other configurations at 12 threads. (The first
  sweep here showed no single-thread gain at all; that was the harness
  timing the installed library for every variant, see the RPATH entry
  under [Setup lessons](#setup-lessons).)
- M4 Pro: nearly linear to 8 threads (7.2–7.7× on the 8 P-cores), and
  the 4 E-cores add about 20% more, for 8.6–8.9× at 12 threads: by far
  the best scaling measured, and 12 threads (every core) is the fastest
  setting. Guidance: on Apple Silicon use every core.
- M4 Pro, one thread: `current` is 2.3–3.4× faster than `noomp` except
  b1_p0 (1.32×), where the old serial code is already fast on this CPU.
  The full tool, b1_p10_z180 on week 286 at 1 thread, takes 12.4 s,
  against 26.8 s on the 165U and 48.5 s on the 10750H.
- 3700X: 8 identical cores without Windows underneath give 5.7–6.6×
  over one thread with `static` (step 10) and 7.5× with `dynamic,64`
  (step 11), as good as the M4 Pro's P-cores (7.2–7.7×). SMT adds 27–45%
  (16 threads: 9.5–10.8×, 12–21× over `noomp`), the best result on any
  machine with SMT. At one thread it gains least from the
  blocked loop of any machine: 1.25× (b1_p0) to 2.05× over `noomp`,
  where the others gain 1.3–3.5×. Every block size gives the same
  time, so it isn't the block falling out of L2; the per-core speed is
  simply low on this loop. The full tool, b1_p10_z180 on week 286 at
  1 thread, takes 41.6 s, and 7.3 s at 8 threads (step 10, static);
  with the step-11 build 41.1 s, 6.8 s at 8 and 5.3 s at 16 threads.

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

On the 10750H, stage1 levels off above 8 threads and stays about 3×
slower than `current` at every thread count. At 12 threads (every
logical CPU) the two `p0` configurations get slower again, with one
b0.5_p0 round at 53 s, but nothing like the 165U's collapse:

| Config | noomp t1 | stage1 t6 | stage1 t8 | stage1 t12 |
|---|---|---|---|---|
| b1_p0_z180 | 82.4 s | 36.7 s | 31.7 s | 33.6 s |
| b1_p10_z180 | 64.6 s | 24.3 s | 20.4 s | 19.0 s |
| b0.5_p0_z180 | 68.4 s | 33.7 s | 31.5 s | 37.6 s (33–53) |
| b0.5_p10_z180 | 65.5 s | 24.4 s | 22.3 s | 21.6 s |

So the per-region cost shows under WSL on both machines, but the
collapse needs the 165U's hybrid cores (or its 15 W limit).

The M4 Pro, native macOS with no WSL, doesn't collapse either, but
stage1 gets slower from 8 to 12 threads in three of the four
configurations, and b1_p0 at 12 threads is back to `noomp` speed
(M1; M2 within 2%):

| Config | noomp t1 | stage1 t8 | stage1 t12 |
|---|---|---|---|
| b1_p0_z180 | 28.1 s | 18.2 s | 26.2 s |
| b1_p10_z180 | 18.5 s | 5.1 s | 5.7 s |
| b0.5_p0_z180 | 25.6 s | 4.8 s | 5.8 s |
| b0.5_p10_z180 | 23.4 s | 5.3 s | 4.4 s |

So the per-region cost isn't a WSL artefact: a native hybrid machine
shows it too once the slower cores join.

On the 3700X at 8 threads (one per core) stage1 takes 17.7, 8.2, 13.8
and 10.6 s for the four configurations, 1.9–3.1× slower than
`current` with `static`, like the 10750H. The step-11 sweep ran it at
16 threads too: 13.5, 7.5, 14.6 and 9.5 s, against 17.6, 8.4, 14.5 and
10.6 s at 8. So on a native machine with identical cores, SMT threads
don't slow stage1 down; it just stays 2.5–4.7× slower than `current`
at 16 threads.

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
| 2 (10750H) | median 0.01, max 0.18 cores (none left out); Windows idle (everything closed, OneDrive, SmartByte stopped) | t1 / t6 / t8 / t12: 1.04 (1.08) / 1.07 (1.17) / 1.07 (1.25) / 1.08 (1.28) |

On the 165U the spread above 8 threads is the machine's own behaviour
(Windows placing vCPUs on P, E and LP-E cores, and the 15 W limit), not
other load.

| Machine | Background (whole machine) | Spread max/min, median (worst): t1 / t8 / t12 |
|---|---|---|
| M1 (M4 Pro) | median 0.19, max 3.19 cores; 99 of 384 runs left out | 1.00 (1.01) / 1.04 (1.14) / 1.03 (1.12) |
| M2 (M4 Pro) | median 0.44, max 2.82 cores; 179 of 384 runs left out | 1.00 (1.02) / 1.05 (1.14) / 1.03 (1.28) |
| 3 (3700X) | median 0.01, max 0.03 cores; none left out (Docker containers paused) | 1.02 (1.04) / 1.03 (1.08) / – |
| 3 (3700X), step 11 | median 0.17, max 1.00 cores; 12 of 192 runs left out (containers paused, mail server running) | t1 / t8 / t16: 1.02 (1.03) / 1.01 (1.04) / 1.02 (1.04) |

On macOS the background figure covers the whole machine, not just a
Linux VM. M2 was busier, but the two Macs agree within 1–4% in almost
every case, so both sets stand. Compare cases there only through the pooled tables.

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

### 2: Lossend (i7-10750H)

Dell Vostro 7500, 16 GB, Windows 11, WSL 2 (7.6 GB, 12 vCPUs), Ubuntu
20.04 (glibc 2.31), conda-forge gcc 13.4. Details in
[notes.txt](Lossend/notes.txt).

- Gold check: `--threads 1 2 6 8 12`, exit 1, 10 minutes: threads all
  identical, 2 configurations differ from gold because of the platform
  (see [Exactness](#1-exactness)) ([w286-check.txt](Lossend/w286-check.txt)).
- Trial: `ab_sweep.py build` 2 min 38 s, one round at 1/60
  ([trial-fixed.txt](Lossend/trial-fixed.txt)). A second trial with a
  plain-flags build ([trial-plain-fixed.txt](Lossend/trial-plain-fixed.txt))
  gave the same times, so the conda-forge compiler flags don't matter.
- Sweep: `--threads 1 6 8 12 --schedules static dynamic,64`, 396 runs,
  1 h 59 min ([blocksweep2.txt](Lossend/blocksweep2.txt),
  [blocksweep2-pooled.txt](Lossend/blocksweep2-pooled.txt)). The first
  sweep and trials timed the installed library for every variant and
  were discarded (see the RPATH entry under Setup lessons); hence the
  tags `blocksweep2` and `trial-fixed`.

### M1: Jims-MacBook-Pro and M2: gs66-glcorps (Apple M4 Pro)

Two Macs with the same chip (8 P-cores, 4 E-cores, 16 MB L2 per P
cluster), 24 GB and 48 GB, macOS 26.7.3, run by an external tester
following [TESTING.md](../TESTING.md). Both built `current` from
`b08526e3` with a clean tree; `noomp`, `stage1` and `current` loaded
three different libraries. No `notes.txt`: macOS reports the core
layout correctly (`physical_cores` 12, 8 performance + 4 efficiency),
so none was needed.

- Gold check: `--threads 1 2 4 8 12`, about 2½ minutes of `gtltcube`
  runs; threads all identical, 4 configurations differ from gold
  because of the platform (see [Exactness](#1-exactness))
  ([M1](Jims-MacBook-Pro/w286-check.txt), [M2](gs66-glcorps/w286-check.txt)).
- Release check (M2, 2026-12-15): the packaged Fermitools 2.5.3 on the
  same six configurations, tag `release-w286-ft253`; every cube
  identical to the threaded build's.
- Trial: one round at 1/60, 16 runs in about 18 s.
- Sweep: `--threads 1 8 12 --schedules static dynamic,64 guided`, 384
  runs, about 35 minutes of runs on each
  ([M1](Jims-MacBook-Pro/blocksweep.txt), [M1 pooled](Jims-MacBook-Pro/blocksweep-pooled.txt),
  [M2](gs66-glcorps/blocksweep.txt), [M2 pooled](gs66-glcorps/blocksweep-pooled.txt)).
  `blocksweep-pooled.txt` was made here with `pool_sweep.py` after the
  results arrived.

### 3: triad (Ryzen 7 3700X)

Desktop server, native Ubuntu 24.04 (glibc 2.39), not WSL; 8 cores, 16
threads, 512 KB L2 per core, 2 × 16 MB L3. It runs 24 Docker
containers: left running for the gold check, paused for the trial and
the sweep. Details in [notes.txt](triad/notes.txt).

- Gold check: default threads (1, 2, 4, 8), exit 0, every cube
  identical to gold ([w286-check.txt](triad/w286-check.txt)).
- Trial: one round at 1/60 ([trial.txt](triad/trial.txt)).
- Sweep: default threads (1, 8) and `static` only, 132 runs
  ([blocksweep.txt](triad/blocksweep.txt),
  [blocksweep-pooled.txt](triad/blocksweep-pooled.txt)). Native Linux
  reports the cores correctly, so the defaults left out 16 threads;
  pass `--threads` explicitly to include the SMT count.

Step 11 rerun, 2026-12-15, from a fresh clone of ScienceTools
`e12c4f63` (map_tools `9933a0c`, Likelihood `fd808e99`), following the
step-11 guide; 20 containers paused and 3 Minecraft servers stopped,
the mail server left running
([step11-notes.txt](triad/step11-notes.txt)).

- Gold check at 1, 2, 4, 8 and 16 threads: every cube identical to the
  1-thread cube and to gold; peak RSS the same at every thread count
  ([step11-w286-check.txt](triad/step11-w286-check.txt)).
- Schedule A/B at 8 and 16 threads, 5 interleaved rounds, block 2048:
  the previous build with `MAP_TOOLS_EXPOSURE_SCHEDULE=dynamic,64`
  and with `static`, against the compiled-in build. Cubes identical in
  all 16 comparisons. Compiled-in / runtime `dynamic,64`: geometric
  mean 1.000 at 8 threads and 1.008 at 16 (each configuration within
  4%); runtime `static` 1.138 and 1.112 ([step11-ab.txt](triad/step11-ab.txt)).
  As on the dev machine, removing the runtime selection gave no
  measurable gain of its own.
- Trial: one round at 1/60 ([step11-trial.txt](triad/step11-trial.txt)).
- Sweep: `--threads 1 8 16`, 192 runs
  ([step11-sweep.txt](triad/step11-sweep.txt),
  [step11-sweep-pooled.txt](triad/step11-sweep-pooled.txt)). Block
  size flat (within 1.5%); 16 threads fastest in every configuration.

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
- **glibc version.** Before the gold check, record `ldd --version |
  head -1` in `notes.txt`. The gold cubes and machine 1 have glibc 2.39.
  Machine 2 (Ubuntu 20.04, glibc 2.31) moved 8 phi bins in the two
  `b1_p10` configurations, so `gold_check.py` exited 1 although every
  threaded cube matched the 1-thread cube. With a glibc other than 2.39,
  expect this, and settle it by running the 2.5.3 release on the
  differing configurations (the proposal's step 10, item 5); see
  [Exactness](#1-exactness).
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
- **Older Ubuntu (20.04 and earlier).** The system gcc (9.4) is below
  the gcc 11 TESTING.md asks for. Install conda-forge's
  `gxx_linux-64=13 gcc_linux-64=13` into `fermidev`. Its activation sets
  `CC`/`CXX`, which the Linux toolchain file picks up. It also adds
  conda-forge's default flags (`-march=nocona -mtune=haswell
  -ftree-vectorize …`), the same ones the release is built with. On
  machine 2 they made no difference to the trial. Older Ubuntu also
  means an older glibc; see the glibc entry above.
- **Conda-forge compilers and RPATH.** Conda-forge's `LDFLAGS` include
  `-Wl,--disable-new-dtags`, so `bench_ltcube` gets a DT_RPATH to
  `$CONDA_PREFIX/lib`, which the loader searches before
  `LD_LIBRARY_PATH`. Every variant then loaded the installed
  `libLikelihood.so` (the Stage 2 code), and `noomp` and `stage1` were
  timed as `current`. A perf profile of `noomp` showing Stage 2's
  `fill_block` gave it away. `ab_sweep.py` now also puts the variant's
  library in `LD_PRELOAD` and, before running, checks with
  `LD_DEBUG=libs` that each variant loads its own library; it stops if
  not. Machine 1 (system gcc, no RPATH) wasn't affected. Any sweep run
  with the conda-forge compilers before this check must be rerun.
- **Old conda.** Conda 23.5 uses the classic solver, which didn't finish
  solving `fermidev` in 17 minutes. Update base first with
  `conda install -n base conda=<latest>`. `conda update conda` under
  the classic solver only updated conda's dependencies. Current conda
  solves the environment in about 5 minutes.
- **Low WSL memory.** WSL gets half the host's RAM by default (7.6 GB on
  a 16 GB machine). That is plenty for every run, but build with
  `--parallel 6` rather than one job per vCPU.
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

A rerun gets a new tag (`blocksweep2`, `trial-fixed`) rather than
overwriting, so the README's links say which run a number came from.
