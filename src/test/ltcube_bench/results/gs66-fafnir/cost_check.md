# Cost check — gs66-fafnir, 2026-11-13

Work order step 1 of the
[ltcube pixel threading plan](../../../../../doc/proposals/ltcube-pixel-threading.md#work-order).
The full data are in `cost_check.json`, in this directory.

- **Build:** `fermidev`, unmodified master, rebuilt and installed 2026-11-13 at 12:00.
- **Machine:** i7-11800H (8 cores) under WSL2. The load average was below 1 at the start.
- **Input:** `ft2_weekly_w009-w552_p310.fits`. This is the LAT data server's
  spacecraft file for MET 239557417–568167908 (query
  `L261113175443FB448F7F37`), renamed only.
  - 9,205,651 rows over 3,803 days, with a median row length of 30 s.
  - Week 512 has no data (the 2018 safe hold), which leaves a 17.6-day gap.
  - SHA-256 `a09c93016148d10342b08c47500409768d684e6ee42ce1726ca66a6c12e07fa9`.
  - The cost check itself ran on an earlier local merge of the FSSC weekly
    files, which is recorded in `cost_check.json` with a different SHA-256.
    That merge had `IN_SAA` corrupted and `TUNITn` missing. Every other
    column's bytes were identical to the server file, and `gtltcube` reads
    neither of those, so the timings still apply.
- **Not used:** `ft2_10years_reduced.fits`. It has no `RA_ZENITH`/`DEC_ZENITH`
  columns, which `LikeExposure::load` needs.
- **Method:** each configuration was run once, so run-to-run spread is not
  yet known. The per-row cost comes from `bench_ltcube` on the first day of
  data (MET 239557417.49 + 86400 s, 2,441 accepted rows).

## Per-configuration cost

| Config | `load()` ms/row | write s | peak RSS MB | full file, serial (h) |
|--------|----------------:|--------:|------------:|----------------------:|
| b1_p0_z180    |  0.679 | 0.09 |   54.6 |  1.7 |
| b1_p0_z105    |  0.568 | 0.08 |   54.7 |  1.5 |
| b1_p10_z180   |  4.484 | 0.53 |  271.4 | 11.5 |
| b1_p10_z105   |  3.708 | 0.53 |  271.3 |  9.5 |
| b0.5_p0_z180  |  4.040 | 0.31 |  135.1 | 10.3 |
| b0.5_p0_z105  |  4.166 | 0.31 |  135.3 | 10.7 |
| b0.5_p10_z180 | 20.979 | 2.21 | 1035.1 | 53.7 |
| b0.5_p10_z105 | 18.365 | 2.26 | 1035.2 | 47.0 |

Running all eight configurations on the full file, serially, would take about 196 h.

## Fixed costs and the FT2 read

- Fixed costs are about 0.6 s for `gtltcube` (start-up, read, write, at b1_p0_z105)
  and about 0.54 s for `bench_ltcube`.
- The filtered read takes about 0.4 s whether the slice is 1 day or 7 days, so
  CFITSIO scans the whole file. Reading a pre-cut 1-day file takes 0.00 s.
  Either way the read is about 1% of a 60 s run, so **no pre-cut file is needed**.
- `load()` takes almost all of the run time in every configuration.

## Proposed slices (all starting at MET 239557417.49417615)

- **Timing set** (8 configs × 2 runners × 3 repeats in 1 h): 10,348 rows, which
  is 4.24 days, up to MET 239923688.37.
  - b0.5_p10 is about 60% of the per-row cost.
- **Test-suite slice** (b1_p0_z105, 60–90 s serial): 104,641–157,491 rows, which
  is 42.9–64.5 days.
