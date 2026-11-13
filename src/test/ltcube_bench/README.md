# gtltcube benchmark harness

Tools for the [ltcube pixel threading plan](../../../doc/proposals/ltcube-pixel-threading.md#implementation-plan).
They don't change any library code.

Everything runs in the active conda environment. For the development
build: `conda activate fermidev`, then `source recipe/activate.sh` from
the top of the ScienceTools checkout. To get results for another version,
switch environments and run the same scripts again. You need `numpy` and
`astropy`.

The default input is
`$CONDA_PREFIX/share/fermitools/data/Likelihood/outref/ft2_weekly_w009-w552_p310.fits`.
It is the LAT data server's spacecraft file for MET 239557417–568167908,
and its manifest sits next to it. `merge_ft2.py` can rebuild it from the
FSSC weekly files. Don't use `ft2_10years_reduced.fits`: it has no
`RA_ZENITH`/`DEC_ZENITH` columns, and `gtltcube` needs them.

| File | Purpose |
|------|---------|
| `cost_check.py` | Work order step 1. Measures the FT2 row count, the per-row `load()` cost of each configuration and the fixed costs. From these it proposes the timing-set and test-suite slices and says whether a pre-cut FT2 file is needed. |
| `run_ltcube_matrix.py` | Runs `gtltcube` (or `bench_ltcube` with `--runner bench`) over the `binsz` × `phibins` × `zmax` matrix, 3 timed repeats each. Writes a cube, a manifest and logs for each configuration, and a results JSON. `--no-timing --jobs N` produces the gold-standard cubes in parallel. |
| `compare_ltcubes.py` | Exact comparison of two cubes, with exit status 0 if they are identical and 1 if not. `--data-only` compares against `bench_ltcube` output. `--digest` prints the per-HDU `COSBINS` SHA-256 and sum. |
| `merge_ft2.py` | Rebuilds the default input from FSSC weekly FT2 files. It copies the `SC_DATA` rows byte for byte, as `ftmerge` does, and writes a manifest with each input's SHA-256. |
| `ltcube_common.py` | Shared helpers. |
| `_launch.py` | Runs each tool as a fresh small process, so its peak memory isn't inflated by the harness's own memory. |
| `../bench_ltcube.cxx` | C++ driver that mirrors `gtltcube` and times the FT2 read, `LikeExposure::load` and `writeFile` separately. It is built as the `bench_ltcube` target but not installed. The scripts look for it with `--bench-exe`, then `$BENCH_LTCUBE`, then `PATH`, then `<checkout>/RelWithDebInfo/Likelihood/` and the other usual build directories. |

Timed runs go one at a time, on an otherwise idle machine. Each run uses
its own empty user `PFILES` directory, so it starts from the system
parameter defaults and doesn't touch `~/pfiles`.

## Where things go

- **Timing logs:** `results/<host>/`, which is committed. Each machine
  gets its own directory.
- **Gold-standard cubes and manifests:** the `outref` directory above.
  List each one in
  [`../likelihood_test_suite/outref-additions.md`](../likelihood_test_suite/outref-additions.md).
- **Other cubes:** wherever `--outdir` points. The 0.5° φ cubes are about
  690 MB each.
