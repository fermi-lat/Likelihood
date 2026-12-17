# Testing the threaded `gtltcube` on your machine

These instructions are for someone who hasn't built the Fermitools
before. They are written for a Mac with Apple silicon (M1–M4). Linux
differences are noted where they matter. Follow the steps in order and
copy the commands as they are.

## What this is and what you'll send back

`gtltcube` computes a livetime cube from spacecraft (FT2) data. On the
`ltcube-threading` branches it can use several CPU cores, and it fills
the cube in blocks of FT2 rows. We have measured it on Intel and AMD
machines. Your run answers two questions for a different kind of CPU:

1. **Is the output still exact?** A cube made with several threads must
   be bit-for-bit identical to the one made with one thread.
2. **Which settings are fastest here?** Mainly the block size. (Step 10
   also compared ways of splitting the work between cores, the
   "schedule"; that is now fixed in the code.)

You will commit your results (small text and JSON files) to the
repository and push them (step 12). Anything large, such as build logs,
is emailed instead.

**Time:** about an hour of your attention, plus 3–4 hours of unattended
running. **Disk:** about 15 GB free. **Network:** for the downloads only.

The results record the machine's host name, CPU model, OS version and the
path of the conda environment (which contains your user name). Nothing
else about the machine or you is recorded.

## 1. Install the prerequisites

1. Xcode command-line tools (compilers' system headers, `git`, `nm`):

   ```
   xcode-select --install
   ```

   If it says they are already installed, that's fine.

2. Homebrew, if you don't have it: see <https://brew.sh>. Then:

   ```
   brew install llvm libomp
   ```

   The build uses Homebrew's `clang` (Apple's doesn't support OpenMP) and
   the OpenMP runtime.

3. Conda. If you don't have it, install Miniforge
   (<https://github.com/conda-forge/miniforge>) and open a new terminal.
   `conda --version` should then print a version.

## 2. Get the code

All the work below happens in `~/ltcube_work`.

First check `git config --get core.autocrlf`. If it prints `true` (common
under WSL when Git is also used on Windows), add `-c core.autocrlf=false`
after `git` in the clone command below, or the scripts are checked out
with Windows line endings and `recipe/activate.sh` fails.

```
mkdir -p ~/ltcube_work && cd ~/ltcube_work
git clone -b ltcube-threading --recurse-submodules -j8 \
    https://github.com/fermi-lat/ScienceTools.git
cd ScienceTools
git submodule status src/Likelihood src/map_tools src/healpix
```

The clone takes a few minutes. The last command prints three lines; none
of them should start with `-` or `+`. The sub-repositories are checked
out at fixed commits ("detached HEAD"), which is expected: don't switch
branches in them until step 12.

## 3. Create the conda environment

From `~/ltcube_work/ScienceTools`:

```
conda env create -n fermidev -f environments/fermitools-develop-osx.yml
conda install -n fermidev -c conda-forge -c fermi \
    "fermitools-data=0.19" numpy astropy
conda activate fermidev
swig -version | grep Version
```

The last line must show SWIG 4.1 or newer. `fermitools-data` brings the
instrument calibration files (CALDB) the tools need at run time.

Every new terminal needs `conda activate fermidev` again (and, after
step 4, `source recipe/activate.sh`).

## 4. Build and install

From `~/ltcube_work/ScienceTools`, with `fermidev` active:

```
cmake -S . -B RelWithDebInfo \
    -DCMAKE_BUILD_TYPE=RelWithDebInfo \
    -DCMAKE_TOOLCHAIN_FILE=cmake/macos-toolchain.cmake \
    -DPython3_EXECUTABLE="$CONDA_PREFIX/bin/python" \
    -DCMAKE_PREFIX_PATH="$CONDA_PREFIX" \
    -DCMAKE_INSTALL_PREFIX="$CONDA_PREFIX" \
    -DBUILD_TESTS=ON 2>&1 | tee configure.log
```

Check the configuration before building:

```
grep -E "^(SWIG_EXECUTABLE|CFITSIO_LIBRARY|OpenMP_CXX_FLAGS|CMAKE_CXX_COMPILER):" RelWithDebInfo/CMakeCache.txt
```

- `SWIG_EXECUTABLE` and `CFITSIO_LIBRARY` must be inside your `fermidev`
  environment (the path contains `envs/fermidev`), not another conda
  environment.
- `OpenMP_CXX_FLAGS` must be set (for example `-fopenmp=libomp`).
- `CMAKE_CXX_COMPILER` must be Homebrew's
  `/opt/homebrew/opt/llvm/bin/clang++`.

Then build (20–40 minutes) and install into the environment:

```
cmake --build RelWithDebInfo --parallel 2>&1 | tee build.log | tail -3
cmake --install RelWithDebInfo > install.log
source recipe/activate.sh
echo "$CALDB"; which gtltcube
```

The build must end without `Error`. The last two lines must print a
`caldb` directory and a `gtltcube` inside `envs/fermidev/bin`. If
anything fails, go to [Troubleshooting](#troubleshooting).

## 5. Smoke test the build (2 minutes)

```
mkdir -p ~/ltcube_work/scratch && cd ~/ltcube_work/scratch
test_Likelihood 2>&1 | tail -3
```

It must end with `OK (47 tests)`. (It writes some files into the
environment and into `scratch`; that's expected.)

## 6. Get the input data

The FT2 files are public, weekly files from the Fermi Science Support
Center, about 3 MB each. Week 286 is the gold-check input; weeks 286–291
merged are the timing input.

```
mkdir -p ~/ltcube_work/data && cd ~/ltcube_work/data
for w in 286 287 288 289 290 291; do
  curl -fO "https://heasarc.gsfc.nasa.gov/FTP/fermi/data/lat/weekly/spacecraft/lat_spacecraft_weekly_w${w}_p310_v001.fits"
done
B=~/ltcube_work/ScienceTools/src/Likelihood/src/test/ltcube_bench
python $B/merge_ft2.py --out ft2_w286-w291.fits lat_spacecraft_weekly_w28*.fits lat_spacecraft_weekly_w29*.fits
```

You should also have received `ltcube_w286_gold.tar.gz` (about 320 MB,
the reference cubes from the development machine). Unpack it here:

```
tar -xzf /path/to/ltcube_w286_gold.tar.gz
ls ltcube_w286/*.fits | wc -l
```

The count must be 6.

## 7. Get the machine ready

For the timing to mean anything, the machine has to be otherwise idle and
running at full speed:

- Plug a laptop into power. Turn off Low Power Mode (System Settings →
  Battery).
- Quit other applications, including browsers, mail, chat and anything
  syncing files (Dropbox, iCloud uploads, Time Machine backups).
- Don't close the lid. The scripts stop the Mac from idling to sleep
  (`caffeinate`), but closing the lid still sleeps it.
- Leave the machine alone while it runs. Checking on it now and then is
  fine.

Record the machine's description:

```
cd ~/ltcube_work/ScienceTools/src/Likelihood/src/test/ltcube_bench
mkdir -p results/$(hostname -s)
(sw_vers; sysctl hw machdep.cpu) > results/$(hostname -s)/lscpu.txt 2>&1
```

## 8. Gold check: is the threaded output exact? (about 15 minutes)

From `ltcube_bench`, with `fermidev` active and `recipe/activate.sh`
sourced:

```
D=~/ltcube_work/data
python gold_check.py --scfile $D/lat_spacecraft_weekly_w286_p310_v001.fits \
    --gold $D/ltcube_w286 --outdir ~/ltcube_work/w286 --skip-large \
    2>&1 | tee results/$(hostname -s)/w286-check.txt
echo "exit status: ${PIPESTATUS[0]}"
```

It runs `gtltcube` for six configurations at 1, 2, 4 and more threads
and prints a table. What the exit status means:

| Status | Meaning | What to do |
|---|---|---|
| 0 | Every cube identical, also to the reference cubes. | Go on. |
| 3 | Threaded cubes identical to the one-thread cubes, but they differ slightly from the reference cubes made on an Intel Linux machine. On Apple silicon this can happen for reasons unrelated to threading (different compiler and floating-point rounding). | Go on. The table shows how large the differences are. |
| 1 | A threaded cube differs from the one-thread cube. | **Stop**, and commit and push `results/<host>/` (step 12). |
| 2 | Something failed to run. | See the messages; [Troubleshooting](#troubleshooting). |

## 9. Short trial run (about 10 minutes)

This builds three versions of the code (the old serial code, the first
threaded version and the current one) and does one quick round, so
problems show up before the long run.

```
python ab_sweep.py build
python ab_sweep.py run --tag trial --config b1_p10_z180 --rounds 1 \
    --fraction 60 --scfile ~/ltcube_work/data/ft2_w286-w291.fits
python ab_sweep.py report results/$(hostname -s)/trial.json
```

- `build` takes several minutes. It temporarily swaps some source files in
  the checkout and puts them back; don't edit anything while it runs. It
  stores the three versions in `~/ltcube_ab`.
- `report` prints one line per case. Every line needs a time; the
  `current` lines should be several times faster than `noomp`.
- Check one line in particular: `current t1` (one thread) should be at
  least about twice as fast as `noomp` (2.5–3.5× on the machines tested
  so far). If they are within about 20% of each other, **stop** and commit
  and push the results (step 12): the three versions are probably all running the
  same library, and the long run would measure nothing.
- If `run` prints `warning: ... couldn't tell which libLikelihood.dylib
  bench_ltcube loads`, carry on, but do the check above, and mention the
  warning when you send the results.

If `build` or `run` stops with an error, send its output (step 12) rather
than working around it.

## 10. The full run (3–4 hours, unattended)

```
python ab_sweep.py run --tag blocksweep --scfile ~/ltcube_work/data/ft2_w286-w291.fits
```

(Step 10 runs added `--schedules static dynamic,64 guided`. The schedule
is now compiled in, so leave it out; `ab_sweep.py` ignores it with a
warning.)

It prints one line per run and saves its results after each one. If it is
interrupted (the Mac slept, a crash, Ctrl-C), run the same command again
with `--resume` added: it continues where it stopped.

## 11. Look at the results

```
python ab_sweep.py report results/$(hostname -s)/blocksweep.json \
    | tee results/$(hostname -s)/blocksweep.txt
```

The second line reports the background load. If it says many runs were
left out (marked `*`), something else was using the CPU; mention it when
you send the results.

## 12. Send the results back

The results go into the `ltcube-threading` branch of the Likelihood
repository, next to the other machines' results. `src/Likelihood` already
holds that branch's code, but the clone checked it out as a bare commit
("detached HEAD", step 2), and Git can only push from a named branch. The
`git switch` below attaches the checkout to `ltcube-threading` without
changing any files, and `git pull` picks up anything pushed since you
cloned. Your new `results/<host>` directory isn't tracked yet and comes
along unchanged.

```
cd ~/ltcube_work/ScienceTools/src/Likelihood
git switch ltcube-threading
git pull --ff-only
git status --short
```

`git status` should list only `src/test/ltcube_bench/results/<host>/`.
If it lists other files, stop and ask before committing. Then:

```
git add src/test/ltcube_bench/results/$(hostname -s)
git commit -m "ltcube harness: $(hostname -s) results (ltcube threading step 10, Mac)"
git push
```

If the push is rejected because someone else pushed in the meantime, run
`git pull --rebase` and push again. The clone used HTTPS, so GitHub asks
for a personal access token, not your password. If you push over SSH
instead, first run
`git remote set-url origin git@github.com:fermi-lat/Likelihood.git`.

Then email the person who asked you to run this. Say which Mac it is (for
example "MacBook Pro, M4 Pro, 14 cores") and mention anything unusual you
noticed. If something failed, also attach `configure.log` and `build.log`
from `~/ltcube_work/ScienceTools`. Don't commit those logs.

## Troubleshooting

When something fails, the most useful thing to send is the exact
command, its full output, and `configure.log`/`build.log`. Common cases:

- **CMake: `Could NOT find OpenMP_CXX`.** Rerun the `cmake -S . -B ...`
  command with `-DOpenMP_ROOT=$(brew --prefix libomp)` added.
- **`OMP: Error #15: Initializing libomp.dylib, but found libomp.dylib
  already initialized`.** Two copies of the OpenMP runtime are being
  loaded (Homebrew's and a conda one). Run
  `conda list -n fermidev | grep -i openmp` and send the output; don't
  set `KMP_DUPLICATE_LIB_OK`, which hides the problem.
- **SWIG errors such as `Syntax error in input`** while building
  `pyLikelihood`: SWIG is older than 4.1. Check `swig -version` and that
  `SWIG_EXECUTABLE` points into `envs/fermidev`.
- **`CALDB is not set`**, or a tool aborts at start-up: run
  `source recipe/activate.sh` from `~/ltcube_work/ScienceTools` in this
  terminal.
- **`dyld: Library not loaded`**: send the message. Don't set
  `DYLD_LIBRARY_PATH` yourself.
- **`No module named astropy` (or `numpy`)**:
  `conda install -n fermidev -c conda-forge numpy astropy`.
- **`ab_sweep.py build`: "working tree differs after restore"**: stop and
  send the output; it names a backup directory.

## Cleaning up afterwards

```
conda env remove -n fermidev
rm -rf ~/ltcube_work ~/ltcube_ab
```

## On Linux

The same steps work on Linux (and WSL) with these differences:

- Step 1: no Homebrew or Xcode; the system `gcc`/`g++` (version 11 or
  newer) is used.
- Step 3: use `environments/fermitools-develop-linux.yml`.
- Step 4: use `-DCMAKE_TOOLCHAIN_FILE=cmake/linux-toolchain.cmake`, and
  `CMAKE_CXX_COMPILER` is `/usr/bin/c++`.
- Step 7: record the machine with `lscpu > results/$(hostname -s)/lscpu.txt`,
  and the glibc version with `ldd --version | head -1` (put it in
  `results/<host>/notes.txt`).
- Step 8: on x86-64 Linux the cubes must also match the reference
  cubes, so a difference there gives status 1, not 3. The reference
  cubes were made with glibc 2.39. With another version (Ubuntu 20.04
  has 2.31), a few bins in the `phibins=10` configurations can differ
  even though every threaded cube matches the one-thread cube. If that
  is the only difference, it isn't a threading fault. Say so when you
  send the results, and include the glibc version.
  Under WSL, also quit Windows programs: the scripts can't see their CPU
  use. The scripts keep Windows from going into standby while they run.
- Step 10: no `--schedules`; the schedule is compiled in since step 11.
- Under WSL, `lscpu` shows the virtual CPUs as pairs of SMT threads
  ("7 cores, 2 threads per core" on a 12-core, 14-thread Core Ultra 7
  165U), so the scripts' default thread counts are wrong. Get the real
  counts from Windows
  (`powershell.exe "Get-CimInstance Win32_Processor | fl NumberOfCores,NumberOfLogicalProcessors"`),
  write them in `results/<host>/notes.txt`, and pass `--threads`
  to `gold_check.py` (step 8) and `ab_sweep.py run` (steps 9 and 10):
  1, 8, the number of cores, and the number of logical processors.
- The results of every machine are summarized in
  [`results/README.md`](results/README.md).
