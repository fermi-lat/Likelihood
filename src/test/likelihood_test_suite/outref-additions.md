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
| `lat_spacecraft_weekly_w286_p310_v001.fits` (+ `.manifest.json`) | local | FSSC weekly spacecraft file, downloaded 2026-11-19 from `https://heasarc.gsfc.nasa.gov/FTP/fermi/data/lat/weekly/spacecraft/`, unchanged. | Week 286, 2013-11-21 to 2013-11-27, 17,026 rows. Chosen as the cleanest standard-survey week nearest the mission midpoint; the manifest has the selection rule and statistics. Same rows as week 286 of `ft2_weekly_w009-w552_p310.fits`. | 2.8 MB | `6d70522a958e0863d8f2ee186aa95208fb764a047fc855c75d3631d198cdec30` | weekly ltcube gold standard |
| `ltcube_fullfile/ltcube_b1_p0_z180.fits` (+ `.manifest.json`) | local | Unmodified master `gtltcube` in `fermidev`, `run_ltcube_matrix.py --tag fullfile-serial`, 2026-11-13. | `ft2_weekly_w009-w552_p310.fits`, whole file; `binsz=1 dcostheta=0.025 phibins=0 zmin=0 zmax=180` (the `gtltcube` defaults). | 16.5 MB | `e4d2bd88ab7ceca3c3b4aeeb69fc8d765c646f48579dcb55af06ab96ac1cf560` | full-file gold standard |
| `ltcube_fullfile/ltcube_b1_p0_z105.fits` (+ `.manifest.json`) | local | As above. | As above, `zmax=105`. | 16.5 MB | `8a40335d4c32fa112d582b41aa79b5eb56398e8f2f7c3253b742114a2cb3c5ed` | full-file gold standard |
| `ltcube_w286/ltcube_{config}.fits` (+ `.manifest.json`), 8 cubes | local | Unmodified master `gtltcube` in `fermidev`, `run_ltcube_matrix.py --no-timing --jobs 4 --tag gold-w286`, 2026-11-19. | `lat_spacecraft_weekly_w286_p310_v001.fits`, whole file; all 8 configurations (`binsz` 1/0.5 × `phibins` 0/10 × `zmax` 180/105, `dcostheta=0.025`, `zmin=0`). Each manifest has the parameters and the per-HDU `COSBINS` digest; `results/gs66-fafnir/gold-w286.json` lists all eight. | 16.5 MB (b1_p0), 66 MB (b0.5_p0), 174 MB (b1_p10), 695 MB (b0.5_p10); 1.9 GB in all | per-file hashes not yet taken; `COSBINS` digests are in the manifests | weekly gold standard |

## Expected additions

From [ltcube pixel threading](../../../doc/proposals/ltcube-pixel-threading.md#implementation-plan):

- **Gold-standard ltcubes** from the unmodified `gtltcube`. Each comes
  with a manifest giving the exact parameters, the time slice, the tool
  version and the input's SHA-256. Which of these get uploaded is still
  open; see "Still open" in the proposal.
  - **Full file:** `b1_p0_z180` and `b1_p0_z105`, made from
    `ft2_weekly_w009-w552_p310.fits`, in `outref/ltcube_fullfile/`.
    Done; listed above. The same run also left full-file cubes for
    `b1_p10` and `b0.5_p0` (66–174 MB each) in that directory. They
    aren't gold standard and aren't planned for upload.
  - **One week:** all 8 configurations, made from
    `lat_spacecraft_weekly_w286_p310_v001.fits`. Done; listed above.
- No pre-cut FT2 slice is needed. The cost check found that the
  whole-file read takes about 0.4 s.
