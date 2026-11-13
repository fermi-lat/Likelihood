# Files to add to `fermitools-test-scripts-data`

This lists the data files we create for Likelihood tests and benchmarks
that belong in the `fermitools-test-scripts-data` package. Until they
are uploaded, they exist only locally in
`$CONDA_PREFIX/share/fermitools/data/Likelihood/outref/`, which is where
the package installs them.

The package's large files are hosted on a web server and downloaded when
the conda package is built (`likelihood_url` and `likelihood_files` in
the package's `recipe/build.sh`). To publish these files:

1. Upload the files to the web host.
2. Add each name to `likelihood_files` in `recipe/build.sh` and to
   `payload.list`, and add its SHA-256 to `MANIFEST.sha256`.
3. Rebuild and release the package.

Add a row for each file as soon as it is created. "Status" is `planned`,
`local` (created, not uploaded) or `uploaded`.

| File | Status | Made by | Inputs and parameters | Size | SHA-256 | Used by |
|------|--------|---------|-----------------------|------|---------|---------|
| `ft2_weekly_w009-w552_p310.fits` (+ `.manifest.json`) | local | LAT data server, 2026-11-13: query `L261113175443FB448F7F37`, spacecraft file only, MET 239557417–568167908. File renamed from `L261113175443FB448F7F37_SC00.fits`, contents unchanged. | 9,205,651 rows, MET 239557417.49–568167907.09, all 31 columns. Has a 17.6-day gap (week 512, the 2018 safe hold). The `SC_DATA` rows are byte-identical to `src/test/ltcube_bench/merge_ft2.py`'s merge of the FSSC weekly files `w009`–`w552_p310_v001`; the manifest has the query parameters and the weekly files' SHA-256s. | 1.51 GB | `a09c93016148d10342b08c47500409768d684e6ee42ce1726ca66a6c12e07fa9` | ltcube threading harness (replaces `ft2_10years_reduced.fits`, which has no zenith columns) |

## Expected additions

From [ltcube pixel threading](../../../doc/proposals/ltcube-pixel-threading.md#implementation-plan):

- **Gold-standard ltcubes** from the unmodified `gtltcube`. Each comes
  with a manifest giving the exact parameters, the time slice, the tool
  version and the input's SHA-256. Which of these get uploaded is still
  open; see "Still open" in the proposal.
  - **Full file:** `b1_p0_z180` and `b1_p0_z105`, made from
    `ft2_weekly_w009-w552_p310.fits`, in `outref/ltcube_fullfile/`.
  - **One week:** all 8 configurations, made from one mid-mission FSSC
    weekly FT2 file. The week hasn't been chosen yet.
- No pre-cut FT2 slice is needed. The cost check found that the
  whole-file read takes about 0.4 s.
