# Proposal: per-pixel threading for `gtltcube`

Status: plan agreed 2026-11-06. Work order step 1 (harness and cost
check) was done on 2026-11-13; step 2 (baselines), step 0 (`LikeExposure`
stores copies) and step 4 (`test_ltcube`) on 2026-11-19; step 5 (Stage 1)
and step 7 (Stage 2) on 2026-11-20. The work order,
tests and benchmarks are in
[Implementation plan](#implementation-plan).

## Summary

`gtltcube` spends almost all of its time in `map_tools::Exposure::fill`.
Each call adds one FT2 interval to every HEALPix pixel of the livetime
cube. The work for each pixel is independent of every other pixel, so we
can split the pixels across threads with OpenMP. The result is
**bit-identical** to the serial code for any thread count, because each
bin still gets the same additions in the same row order.

We propose two stages:

1. **Stage 1 (small change, in `map_tools`):** parallelize the pixel loop
   inside each `Exposure::fill*` call. This is about 30 lines in
   `map_tools/src/Exposure.cxx` plus a CMake link line. No API changes.
2. **Stage 2 (larger change, in `map_tools` and `Likelihood`):** have
   `LikeExposure::load` collect blocks of accepted FT2 rows and fill both
   cubes (`EXPOSURE` and `WEIGHTED_EXPOSURE`) in one parallel pass over
   pixels. This cuts thread start-up overhead and memory traffic by
   roughly the block size.

Ship Stage 1 first. It is also the baseline for deciding whether Stage 2
is worth doing.

The alternative is splitting by time (a partial cube per time chunk,
summed at the end, as `gtltsum` and `GtBurst/gtapps_mp/gtltcube_mp.py`
do). That is also correct, but it needs one copy of both cubes per
thread, and the float32 bins round differently, so the output is not
bit-identical. See [Why not split by time](#why-not-split-by-time).

## How the code works today

`gtltcube` (`src/makeExposureCube/makeExposureCube.cxx`) builds a
`LikeExposure`, which holds two `map_tools::Exposure` objects: itself
(`EXPOSURE`) and `m_weightedExposure` (`WEIGHTED_EXPOSURE`). Each one is
a `HealpixArray<CosineBinner>`. A `CosineBinner` is a
`std::vector<float>` of cos θ bins, plus φ bins if `phibins > 0`.

`LikeExposure::load` (`src/LikeExposure.cxx`) walks the FT2 rows. For
each row that overlaps the GTIs it makes **two** calls:

```cpp
fill(dirz, zenith, deltat*fraction);                              // EXPOSURE
m_weightedExposure->fill(dirz, zenith, deltat*fraction*weight);   // WEIGHTED_EXPOSURE
```

or the `fill_zenith(dirz, dirx, zenith, ...)` versions when
`phibins > 0`.

Each `fill*` (`map_tools/src/Exposure.cxx`) runs `std::for_each` over
`m_dir_cache`, a `std::vector<std::pair<CosineBinner*, Simple3Vector>>`
with one entry per pixel. `Exposure::Filler::operator()`, for one pixel:

1. If a zenith cut is active, it skips the pixel when
   `pixeldir·zenith` is outside (`m_zcut`, `m_zmaxcut`).
2. It computes cos θ: `pixeldir·dirz`. With φ binning it instead rotates
   `pixeldir` into instrument coordinates and takes `z()` and `phi()`.
3. It calls `CosineBinner::fill(costheta[, phi], deltat)`, which does
   `bin += deltat`. The φ version adds `deltat` to two bins: the cos θ
   bin and the matching φ bin.
4. It adds `deltat` to the Filler's `m_total` (accepted) or `m_lost`
   (cut). These only feed `Exposure::total()` and `lost()`, which are
   printed by `map_tools`' `exposure_cube` but **not written to the
   ltcube file**.

At the default `binsz=1` there are 49,152 pixels (nside 64); at
`binsz=0.5` there are 196,608 (nside 128). Each `CosineBinner` holds
`nbins × (1 + phibins)` floats: 40 with no φ bins, 440 at `phibins=10`.
The pointing transform is built once per row, in the `Filler`
constructor. All per-pixel work only reads the row's vectors and writes
that pixel's own `CosineBinner`.

`map_tools`' own `Exposure::load` / `processEntry` (used by
`exposure_cube`) also bins through `fill_zenith`, so it picks up Stage 1
too.

## Stage 1: parallel pixel loop inside `Exposure::fill*`

Keep `Filler` exactly as it is. Give each thread its own copy of the
row's `Filler`, split `m_dir_cache` across threads with a static
schedule, and add up the per-thread `total`/`lost` at the end.

```cpp
// map_tools/src/Exposure.cxx

#include <exception>

namespace {
   // Apply one row's Filler to every pixel, splitting pixels across
   // OpenMP threads. Each pixel's CosineBinner is touched by exactly one
   // thread, so no locking is needed.
   template <class Cache, class F>
   void parallel_fill(Cache & cache, const F & proto, int nthreads,
                      double & total, double & lost) {
      // With nthreads <= 1 (the default) skip the OpenMP region and run
      // the original loop. Running the region on one thread was 7-10%
      // slower (see work order step 5).
      if (nthreads <= 1) {
         F filler = std::for_each(cache.begin(), cache.end(), proto);
         total = filler.total();
         lost = filler.lost();
         return;
      }
      const long npix(static_cast<long>(cache.size()));
      double my_total(0), my_lost(0);
      std::exception_ptr error;
#pragma omp parallel num_threads(nthreads) \
                     reduction(+:my_total, my_lost)
      {
         F filler(proto);
#pragma omp for schedule(static)
         for (long i = 0; i < npix; i++) {
            try {
               filler(cache[i]);
            } catch (...) {
               // An exception must not leave the parallel region (that
               // calls std::terminate). Keep the first one and rethrow
               // it on the calling thread.
#pragma omp critical(exposure_fill_error)
               if (!error) error = std::current_exception();
            }
         }
         my_total += filler.total();
         my_lost += filler.lost();
      }
      if (error) std::rethrow_exception(error);
      total = my_total;
      lost = my_lost;
   }
}

void Exposure::fill(const astro::SkyDir& dirz, const astro::SkyDir& zenith, double deltat)
{
    double total, lost;
    parallel_fill(m_dir_cache, Filler(deltat, dirz, zenith, m_zcut, m_zmaxcut),
                  numThreads(), total, lost);
    addtotal(total);
    m_lost += lost;
}
```

The thread count belongs to each `Exposure` object, not to the process,
so that no other tool changes behaviour:

```cpp
// map_tools/map_tools/Exposure.h
public:
    /// Threads used by fill*() and fill_block(). The default is 1
    /// (serial). 0 means the OpenMP default (OMP_NUM_THREADS, otherwise
    /// every core).
    void setNumThreads(int n) { m_nthreads = n; }
    /// The resolved count: 0 becomes omp_get_max_threads().
    int numThreads() const;
private:
    int m_nthreads; ///< set to 1 in every constructor
```

Both constructors initialise `m_nthreads(1)`, including the one that
reads a file, and the implicit copy constructor copies it.
`LikeExposure` adds a `setNumThreads(int)` that sets both itself and
`m_weightedExposure`. `gtltcube` calls it with its `nthreads` parameter
before `load()`. Nothing calls `omp_set_num_threads`, so other OpenMP
code in the same process is not affected either.

`Filler` is a private nested class of `Exposure`. A free function
template can still use it, because `F` is deduced and the private name
`Exposure::Filler` is never written outside the class. If a compiler
objects, make `parallel_fill` a private static member template instead.
The body stays the same. `fill(dirz, deltat)` and
`fill_zenith(...)` change the same way. `fill(dirz, deltat)` keeps its
current behaviour of calling `addtotal(deltat)` and ignoring the Filler's
totals.

The `Filler` copy is the per-thread state. It holds the row's
`HepRotation` and vectors, which are read-only, and its own
`m_total`/`m_lost` accumulators.

### Build change

The top-level `CMakeLists.txt` already does
`find_package(OpenMP REQUIRED COMPONENTS CXX)`, and `Likelihood` already
links `OpenMP::OpenMP_CXX`. `map_tools` does not, so add:

```cmake
# map_tools/CMakeLists.txt
target_link_libraries(map_tools PUBLIC tip healpix astro hoops st_app st_stream irfLoader
                      OpenMP::OpenMP_CXX)
```

This affects every user of `map_tools::Exposure`: `Likelihood`
(`gtltcube`, `ExposureCube`), `map_tools`' own `exposure_cube` and
`exposure_map`, `SolarSystemTools` (`ExposureSun`, `LikeExposureSun`),
`skymaps` and the pyLikelihood SWIG wrapper. None of them change
behaviour, apart from `total()`/`lost()` rounding (see
[Determinism](#determinism)).

### Expected cost and limits

- **Fork/join for every row, twice.** Every accepted FT2 row now opens
  two parallel regions, one per cube. Each region does 49,152 pixel
  updates, which should be much more work than the few microseconds an
  OpenMP region costs. This needs measuring, especially for larger
  `binsz`, where there are fewer pixels.
- **Memory bandwidth.** Each row streams through every pixel's
  `CosineBinner`:

  | Case | Floats per pixel | Per cube | Both cubes |
  |------|------------------|----------|------------|
  | `binsz=1`, no φ | 40 (160 B) | 7.9 MB | 16 MB |
  | `binsz=0.5`, no φ | 40 (160 B) | 31 MB | 63 MB |
  | `binsz=1`, `phibins=10` | 440 (1.76 KB) | 86 MB | 173 MB |

  With φ bins each fill also writes two floats per pixel, not one.
  Whether the cubes fit in cache depends on the machine. The
  development laptop (i7-11800H) has 1.25 MB of L2 per core and 24 MB of
  shared L3, so both default cubes fit in L3 there, and Stage 1 may
  scale well in the default case. The 0.5° and φ cases don't fit
  anywhere, and a server part with less L3 per core may not fit even
  the default case. Once the cubes don't fit, Stage 1 may stop scaling
  when it saturates memory bandwidth. This is the main reason for
  Stage 2, and it is why the benchmarks need more than one machine.
- **Duplicate geometry.** The two cubes recompute the same cos θ, φ and
  zenith test for every pixel. Stage 2 removes this.

## Stage 2: blocked rows, both cubes in one pass

Turn the loops inside out: for a **block** of FT2 rows, give each thread
a range of pixels, and have it apply every row in the block, in order,
to its pixels in both cubes. While a thread works through a block, each
pixel's bins stay in its cache.

### New `map_tools::Exposure` API

```cpp
// map_tools/map_tools/Exposure.h
public:
    /// One accepted FT2 interval, ready to be binned.
    struct Interval {
        astro::SkyDir dirz, dirx, zenith;
        double deltat;          ///< added to *this
        double weighted_deltat; ///< added to the weighted cube, if any
    };

    /// Add every interval in rows, in order, to *this and (if non-null)
    /// to weighted. weighted must have been built with the same pixel
    /// size, cos-theta binning and zenith cuts as *this.
    void fill_block(const std::vector<Interval>& rows,
                    bool use_phi,
                    Exposure* weighted = 0);
```

```cpp
// map_tools/src/Exposure.cxx
void Exposure::fill_block(const std::vector<Interval>& rows, bool use_phi,
                          Exposure* weighted)
{
    // Serial pre-pass: do the astro/CLHEP work once per row, on this
    // thread, and keep the results in plain arrays.
    struct RowGeom {
        Simple3Vector dirz, zenith;
        CLHEP::HepRotation rot;
        double deltat, wdeltat;
    };
    std::vector<RowGeom> geom;
    geom.reserve(rows.size());
    for (const Interval& r : rows) {
        RowGeom g;
        g.dirz = Simple3Vector(r.dirz());
        g.zenith = Simple3Vector(r.zenith());
        if (use_phi) {
            g.rot = astro::PointingTransform(r.dirz, r.dirx).localToCelestial().inverse();
        }
        g.deltat = r.deltat;
        g.wdeltat = r.weighted_deltat;
        geom.push_back(g);
    }

    const bool cut(!(m_zcut == -1 && m_zmaxcut == 1));
    const long npix(static_cast<long>(m_dir_cache.size()));
    double total(0), lost(0);

    const int nthreads(numThreads());
#pragma omp parallel for schedule(static) num_threads(nthreads) \
                         if(nthreads > 1) reduction(+:total, lost)
    for (long i = 0; i < npix; i++) {
        CosineBinner& pix(*m_dir_cache[i].first);
        CosineBinner* wpix(weighted ? weighted->m_dir_cache[i].first : 0);
        const Simple3Vector& pixeldir(m_dir_cache[i].second);
        for (const RowGeom& g : geom) {        // row order preserved per pixel
            if (cut) {
                double z(pixeldir.dot(g.zenith));
                if (!(z > m_zcut && z < m_zmaxcut)) { lost += g.deltat; continue; }
            }
            if (use_phi) {
                CLHEP::Hep3Vector inst(pixeldir.transform(g.rot));
                double costheta(inst.z()), phi(inst.phi());
                pix.fill(costheta, phi, g.deltat);
                if (wpix) wpix->fill(costheta, phi, g.wdeltat);
            } else {
                double costheta(pixeldir.dot(g.dirz));
                pix.fill(costheta, g.deltat);
                if (wpix) wpix->fill(costheta, g.wdeltat);
            }
            total += g.deltat;
        }
    }
    addtotal(total);
    m_lost += lost;
    // The weighted cube's total()/lost() are not updated here. Nothing
    // reads them for the weighted cube today; if that matters, track
    // them separately.
}
```

The pixel at index `i` in `weighted->m_dir_cache` must be the same
pixel as index `i` in `this->m_dir_cache`. That holds when both objects
come from the same constructor arguments, which is how `LikeExposure`
builds them. `fill_block` should check that the two cache sizes match
and throw if they don't.

### `LikeExposure::load` changes

Replace the two `fill*` calls per row with appending to a block, and
flush the block when it is full and after the loop:

```cpp
// Likelihood/src/LikeExposure.cxx (inside load)
std::vector<map_tools::Exposure::Interval> block;
block.reserve(s_blockSize);
const bool use_phi(healpix::CosineBinner::nphibins() != 0);
...
if (acceptInterval(start, stop, m_timeCuts, m_gtis, fraction)) {
   ...
   map_tools::Exposure::Interval r;
   r.dirz = astro::SkyDir(ra, dec);
   r.dirx = astro::SkyDir(rax, decx);
   r.zenith = astro::SkyDir(ra_zenith, dec_zenith);
   r.deltat = deltat*fraction;
   r.weighted_deltat = deltat*fraction*weight;   // same expression as today
   block.push_back(r);
   if (block.size() == s_blockSize) {
      fill_block(block, use_phi, m_weightedExposure);
      block.clear();
   }
   m_numIntervals++;
}
...
if (!block.empty()) {
   fill_block(block, use_phi, m_weightedExposure);
}
```

`s_blockSize` is a compile-time constant. Whether users also get a hidden parameter for it is decided in work order step 11, from the other machines' results. The
pixel loop reads the whole block of rows once per pixel, so the block
should stay in L2. A `RowGeom` is about 140 bytes: two 3-vectors, a
3×3 rotation and two doubles. So 4,096 rows is about 560 KB, almost
half the L2 on the development laptop (1.25 MB), and it shares that L2
with the pixels' bins. Even 256 rows cuts the traffic to the cubes by
256×. The benchmark sweeps 128, 256, 512, 1024 and 4096 rows and picks
the knee of the curve (see [Implementation plan](#implementation-plan)).

The per-pixel body of `fill_block` needs the same try/catch and rethrow
as `parallel_fill` (see [Exceptions](#exceptions)).

The progress dots still print from the row loop on the main thread, so
they no longer line up exactly with the binning work. That is
cosmetic.

## Thread safety

What the parallel loops touch, and why each one is safe:

| Item | Access in the parallel region | Why it is safe |
|------|-------------------------------|----------------|
| `CosineBinner` per pixel | read/write | Each pixel index belongs to exactly one thread. |
| `CosineBinner::s_nbins`, `s_cosmin`, `s_sqrt_weight`, `s_phibins` (process-wide statics) | read | Set before any filling: `setPhiBins` in `makeExposureCube::createDataCube`, `setBinning` in the `Exposure` constructor. Nothing changes them during `load`. |
| `m_dir_cache[i].second` (pixel direction) | read | Built once in `create_cache`. |
| Row geometry (`Filler` copy or `RowGeom`) | read | Built on the calling thread before the region. |
| `m_zcut`, `m_zmaxcut` | read | Constant after construction. |
| `total` / `lost` | write | OpenMP `reduction`. |
| `astro::SkyDir`, `astro::PointingTransform` | not touched | All `astro` calls stay on the calling thread, so we don't depend on `astro` being thread-safe. |

**False sharing.** Each `CosineBinner`'s data is its own heap block.
With `schedule(static)`, each thread gets one contiguous range of
pixels, so two threads can only write to the same cache line at the
edges of their ranges, if neighbouring blocks were allocated next to
each other. That effect is negligible.

**Existing hazard to fix first.** `LikeExposure` stores `m_timeCuts` and
`m_gtis` as **const references** to locals in
`makeExposureCube::createDataCube`. These references already dangle:
`m_exposure` outlives `createDataCube`, because `ExposureCube::run`
calls `m_exposure->writeFile()` after `createDataCube` returns. Today
this is harmless only because nothing after `load()` reads them;
`writeFile` uses the copied `m_tmin`/`m_tmax`. Any later change that
reads them afterwards, or loads on another thread, would read freed
memory. Changing both members to stored copies is step 0 of the plan.
`SolarSystemTools`' `LikeExposureSun` has the same reference members;
it isn't part of this plan. (Also listed in the Gotchas of
[../architecture/exposure-and-livetime.md](../architecture/exposure-and-livetime.md).)

### Exceptions

An exception that escapes an OpenMP parallel region calls
`std::terminate`. Today, an exception thrown while filling reaches
`gtltcube`'s top-level catch and is reported. Both stages must catch
inside the region, keep the first exception, and rethrow it on the
calling thread after the region (see `parallel_fill` above). On the
normal path this costs nothing.

At least one throw can happen in practice.
`CosineBinner::fill(costheta, phi, value)` (`healpix/src/CosineBinner.cxx`)
clamps the cos θ index but not the φ index. `phi_index(phi)` returns
`s_phibins` when `folded_phi(phi)` is exactly 1, which happens when
`fmod(phi, π/2)` is exactly π/4, for example when a pixel's instrument
x and y components are exactly equal. The bin index
`(phibins+1)*nbins + ci` is then one past the end, and `at()` throws
`std::out_of_range`. It is rare, but it is reachable. Clamping the φ
index the way `ci` is clamped would not change any output the current
code produces, because those runs abort today. So it can be fixed
separately, in `healpix`. Record it in `healpix`'s known issues.

## Determinism

- **COSBINS (what goes in the file): bit-identical** to the serial code
  for any thread count and any block size. Each bin receives the same
  sequence of `float += double` updates, in FT2 row order, with values
  computed by the same expressions. Threads only change *which core*
  does a pixel, never the order of additions *within* a pixel.
- **`Exposure::total()` / `lost()`: not bit-identical.** These are sums
  over pixels, and the reduction changes their order. They are only
  printed by `map_tools`' `exposure_cube` and are not in the ltcube
  file.

- **Compiler contraction (Stage 2).** Bit-identity also assumes that the
  new code does the same floating-point operations as `Filler`. Stage 1
  reuses `Filler` unchanged. Stage 2 rewrites the dot product and the
  rotation inside `fill_block`. If the compiler fuses a multiply and an
  add (FMA) in one place but not the other, the last bits differ.
  - x86-64 without `-march` flags that enable FMA cannot emit FMA, so
    the two paths cannot differ there. Our RelWithDebInfo build uses
    `-O2 -g` with no `-march`.
  - arm64 (Apple silicon) has FMA in its base instruction set, and
    clang contracts within an expression by default.

  To keep the two paths the same, `fill_block` should call the same
  `Simple3Vector::dot` and `transform` members that `Filler` uses,
  rather than writing the arithmetic out again. Don't build
  `Exposure.cxx` with `-ffp-contract=off` to force agreement: that would
  also change the serial results on arm64 relative to the current arm64
  release.

The goal is bit-identical output on every platform, but only x86-64
Linux can be tested on the development machine. Someone with a Mac must
run the same comparison on arm64 before release.

So the regression test is strict: run `gtltcube` with `nthreads=1` and
`nthreads=N`, and compare both `EXPOSURE` and `WEIGHTED_EXPOSURE`
`COSBINS` columns for exact equality, with `phibins=0` and `phibins>0`,
and with and without a `zmax` cut. Both stages must also reproduce the
gold-standard cubes made by the unmodified code exactly. The tests and
reference outputs are in [Implementation plan](#implementation-plan).

## Controlling the thread count

OpenMP uses all available cores by default and honours
`OMP_NUM_THREADS`. Decided (2026-11-06):

- **`gtltcube` gets a hidden `nthreads` parameter, default 1.**
  `ExposureCube::createDataCube`
  (`src/makeExposureCube/makeExposureCube.cxx`) passes it to
  `LikeExposure::setNumThreads` before `load()`. `0` means "OpenMP
  default", which honours `OMP_NUM_THREADS` and otherwise uses every
  core. gt tools often run on shared batch nodes, where grabbing every
  core is unfriendly, so users opt in. The diffrsp and srcmaps proposals
  use the same convention. Nobody calls `omp_set_num_threads`; the count
  is per `Exposure` object (see Stage 1). The parameter goes in
  `pfiles/gtltcube.par` and in
  `fermitools-fhelp/fhelp_files/gtltcube.txt`.
- **Process-level wrappers.** `GtBurst/gtapps_mp/gtltcube_mp.py` runs
  one `gtltcube` per core. Because `nthreads` defaults to 1, its child
  processes stay single-threaded, and it needs no change as long as it
  doesn't pass `nthreads`.
- **Other `map_tools::Exposure` users stay single-threaded.** This
  covers `exposure_cube`, `SolarSystemTools`, `skymaps` and
  pyLikelihood. Each `Exposure` defaults to one thread, so these users
  run exactly as before, even when `OMP_NUM_THREADS` is set, until their
  own code calls `setNumThreads`. The goal for now is no impact on any
  tool other than `gtltcube`. Later, once we've looked at how they are
  used, they might default to every core or to some reasonable count
  above 1.
- **`SolarSystemTools`' `ExposureSun`** has separate fill loops with the
  same structure. It is out of scope here and becomes a follow-up once
  Stage 1 has numbers.

## Why not split by time

Filling a separate partial cube per time chunk and adding them up is
correct. The cube is a linear sum over FT2 rows, and `acceptInterval`'s
GTI-overlap fractions split a boundary-straddling row exactly. But:

- It needs one extra pair of cubes per thread: about 16 MB at nside 64
  with no φ, and much more with φ bins or finer `binsz`.
- It changes the order of float32 additions, so the output differs from
  the serial code in the last bits. Every regression comparison then
  needs a tolerance.
- It still needs a final reduction pass over all pixels.

Splitting by pixel avoids all three.

## Implementation plan

The original open questions are answered here and in
[Controlling the thread count](#controlling-the-thread-count). The
guiding rule: **before any code changes, run the unmodified tool to get
both a timing baseline and a gold-standard output.** Every later step
is checked against both. Output is compared with the gold standard;
timing is compared with the baseline at every step, not just at the
end (see [Monitoring at every step](#monitoring-at-every-step)). We may
later decide that some output differences are acceptable, but the
decision needs the unmodified baseline to compare against.

### Environment and inputs

- **Scripts run in whatever conda environment is active.** They find
  everything through `$CONDA_PREFIX` and the tools on `PATH`, and never
  hard-code an environment. To get results from another version, switch
  environments and run the same scripts again.
  - **Development build:** the `fermidev` environment. After
    `conda activate fermidev`, run `source recipe/activate.sh` from the
    top of the ScienceTools checkout. That sets `CALDB`, `PFILES`,
    `FERMI_INST_DIR` and the other variables the tools need. The
    `recipe/` directory is at the top level of every ScienceTools
    checkout.
  - **Current public release:** Fermitools 2.5.3 (the `FT-2.5.3`
    environment on the development machine).
- **Large input:**
  `$CONDA_PREFIX/share/fermitools/data/Likelihood/outref/ft2_weekly_w009-w552_p310.fits`.
  - It is the LAT data server's spacecraft file for MET 239557417 to
    568167908 (query `L261113175443FB448F7F37`, 2026-11-13), renamed.
  - It has 9,205,651 30-second rows and all 31 columns.
  - Week 512 has no data (the 2018 safe hold), which leaves a 17.6-day
    gap.
  - Its `SC_DATA` rows are byte-identical to the FSSC weekly files
    `w009`–`w552_p310_v001` joined end to end. `merge_ft2.py` rebuilds
    the file from those weekly files, and the manifest next to it lists
    the query parameters and each weekly file's SHA-256.
  - It exists only locally for now. It is listed in `outref-additions.md`
    (see below) for upload with `fermitools-test-scripts-data`.
  - We don't use `ft2_10years_reduced.fits` from the same package. It has
    only 7 columns and no `RA_ZENITH`/`DEC_ZENITH`, which
    `LikeExposure::load` reads for every row, so `gtltcube` fails on it.
- **Single-week inputs:** the FSSC weekly files themselves
  (`lat_spacecraft_weekly_wNNN_p310_v001.fits`). They are fixed
  versions, so a cube made from one is tied to a file with a known
  SHA-256.
  - The weekly gold standard uses **week 286** (2013-11-21 to
    2013-11-27, 17,026 rows), stored in the same `outref` directory with
    a manifest.
  - It was chosen from weeks 220–340 as the week nearest the mission
    midpoint (week 280.5) that has only SAA-length gaps, a full row
    count, at least 99.5% of rows in normal science mode with good data
    quality, and standard ±50° rocking all week (no pointed
    observations).
  - Near the midpoint, weeks 272–274, 281–282 and 284 fail the rocking
    test because they contain pointed observations, and from week 289
    nearly every week through 2014 fails it (the modified survey
    profile). The rest miss on data quality, row count or a gap longer
    than an SAA passage. Only 222, 286, 287
    and 311 pass every test. Week 287 ends at the December 2013 profile
    change.
- **Small input:** `data/oneday_scData_0000.fits` in this package. It is
  simulated, has 2,882 rows and covers MET 0–86430.
- **New data files** go in the same `outref` directory, where
  `fermitools-test-scripts-data` will eventually install them. This
  covers the FT2 input, the gold-standard cubes and their manifests.
  Each one is listed in
  [`../../src/test/likelihood_test_suite/outref-additions.md`](../../src/test/likelihood_test_suite/outref-additions.md).
  Until the files are uploaded to the package's web host and the
  package is rebuilt, they exist only locally.
- **Timing logs** are specific to each machine and are not package data.
  They go in `src/test/ltcube_bench/results/` in this repository, one
  directory per machine.
- **Python:** the harness uses `numpy` and `astropy`. Adding them to the
  development environment and to the package requirements for
  development is a separate change.
- **Not used as a reference:** `ltcube_12years_zmax105.fits` in the same
  directory. Nobody knows the parameters it was made with. We make our
  own cubes, with the parameters recorded.
- **Platform:** only x86-64 Linux can be tested on the development
  machine (8-core i7-11800H under WSL2). See
  [Determinism](#determinism) for arm64.

### Configuration matrix

| Parameter | Values |
|-----------|--------|
| `binsz` | 1, 0.5 |
| `phibins` | 0, 10 |
| `zmax` | 180 (no cut), 105 |
| `dcostheta`, `zmin` | 0.025, 0 (defaults) |
| `nthreads` (changed code only) | 1, 2, 4, 8 |
| Stage 2 block size | 128, 256, 512, 1024, 4096 |

Since `gtltcube` has no event file here, `tmin`/`tmax` come from the FT2
file's own time range unless a time slice is given. Every run writes a
manifest next to its output that records the full parameter list.

Configurations are named `b{binsz}_p{phibins}_z{zmax}`, for example
`b1_p0_z180`, which is exactly the `gtltcube` default.

**Cost check results (2026-11-13).** These come from one run of each
configuration on the unmodified master build, on the first day of the
mission (2,441 accepted rows). They were measured on the development
laptop. The full results are in
`src/test/ltcube_bench/results/gs66-fafnir/cost_check.md`.

| Config | `load()` ms/row | Peak RSS (1-day slice) | Full file, serial |
|--------|----------------:|-----------------------:|------------------:|
| b1_p0_z180    |  0.68 |   55 MB |  1.7 h |
| b1_p0_z105    |  0.57 |   55 MB |  1.5 h |
| b1_p10_z180   |  4.48 |  271 MB | 11.5 h |
| b1_p10_z105   |  3.71 |  271 MB |  9.5 h |
| b0.5_p0_z180  |  4.04 |  135 MB | 10.3 h |
| b0.5_p0_z105  |  4.17 |  135 MB | 10.7 h |
| b0.5_p10_z180 | 20.98 | 1035 MB | 53.7 h |
| b0.5_p10_z105 | 18.37 | 1035 MB | 47.0 h |

- **Everything outside `load()` takes about 0.6 s per run.** That covers
  start-up, the FT2 read and the write, so `load()` is almost all of the
  run time in every configuration.
- **The filtered FT2 read takes about 0.4 s whatever the slice.** CFITSIO
  scans the whole file, but that is still only about 1% of a test, so no
  pre-cut FT2 file is needed.
- **A full-file run holds about 1.5 GB for the filtered table.** CFITSIO
  keeps an in-memory copy of every row that passes the filter, for the
  whole run. All eight configurations at once would need about 15 GB
  including the cubes, against about 13 GB available on the laptop, so
  full-file runs go one at a time.
- **The estimates come from 2008 data.** The rocking profile changed in
  2009 and again after 2018, which might have changed the z105 costs.
  The full-file run below shows that the estimates hold anyway.

**Full-file serial run (2026-11-13 to 2026-11-18).** One run of each
configuration except b0.5_p10 over the whole of
`ft2_weekly_w009-w552_p310.fits`, with the unmodified master `gtltcube`
in `fermidev`, one at a time on the development laptop. The results are
in `src/test/ltcube_bench/results/gs66-fafnir/fullfile-serial.json`.

| Config | Estimate | Actual | Difference | Peak RSS | Cube size |
|--------|---------:|-------:|-----------:|---------:|----------:|
| b1_p0_z180    |  1.74 h |  1.43 h | −18% | 1497 MB |  16.5 MB |
| b1_p0_z105    |  1.45 h |  1.43 h |  −1% | 1497 MB |  16.5 MB |
| b1_p10_z180   | 11.47 h | 11.57 h |  +1% | 1713 MB | 174 MB |
| b1_p10_z105   |  9.48 h |  8.40 h | −11% | 1713 MB | 174 MB |
| b0.5_p0_z180  | 10.33 h | 10.97 h |  +6% | 1577 MB |  66 MB |
| b0.5_p0_z105  | 10.65 h | 10.14 h |  −5% | 1577 MB |  66 MB |

- **Every run came in within −18% to +6% of its estimate.** That is
  close enough to size the speed-up slices from the cost check. The six
  runs took 43.9 h in total.
- **Peak memory is the 1.5 GB filtered FT2 table plus the cubes.** The
  φ-binned cubes add about 215 MB, the extra the cost check measured.
- **Standby freezes WSL runs.** On a laptop with Modern Standby, Windows
  goes into standby when the display turns off, even with sleep turned
  off, and that freezes the WSL VM. The weekend run got about 2 h of CPU
  in 63 h until a power request was held. The harness now holds one for
  the length of every run (`--no-keep-awake` turns it off). The frozen
  time doesn't count in the timings above: in WSL the monotonic clock
  stops with the VM, and each run's wall time matches its CPU time.

**Inputs, by purpose.** The gold standard checks that the output hasn't
changed; the speed-up benchmark measures how much faster the code is.
They need different inputs:

- **Gold standard:**
  - all 8 configurations on week 286 (see
    [Environment and inputs](#environment-and-inputs)). About 16
    minutes serially in total;
  - the full file for `b1_p0_z180` and `b1_p0_z105`, which take 1.5–1.7
    h each.
- **Speed-up benchmark:** each configuration gets its own slice, sized so
  that the serial run takes about 5 minutes. That keeps an 8-thread run
  at 30–40 s or longer, which is long enough to keep timing noise and
  turbo-to-sustained clock changes small, and to make the fixed costs
  minor:

  | Configs | Slice for about 5 min serial |
  |---------|------------------------------|
  | b1_p0 | about 6 months |
  | b1_p10, b0.5_p0 | about 4–5 weeks |
  | b0.5_p10 | about 1 week |

  One week alone is too short for the fast configurations. A week of
  b1_p0 takes about 10 s serially, so it would be 1.5–2 s at 8 threads.
  The fixed 0.6 s would then cap the full-tool speed-up near 5.6×, and
  run-to-run noise would be a large share of the time.

### Harness pieces (no library changes)

These live in `src/test/ltcube_bench/`, except the driver. Its
`README.md` describes each one.

1. **`run_ltcube_matrix.py`: full-tool runs.**
   - Runs `gtltcube` for each selected configuration in the active
     environment. With `--runner bench`, it runs `bench_ltcube` instead.
   - Each run is repeated 3 times. It records the median and spread of
     wall time, and peak RSS from `os.wait4`'s rusage.
   - Each tool runs under a small launcher process (`_launch.py`). On
     Linux a forked child's peak RSS starts at the parent's resident
     size, so forking directly from the harness, which has the FT2 file
     mapped, reported 1.8 GB for every run.
   - It gives each run its own empty user `PFILES` directory, so leftover
     `~/pfiles` values don't leak in, and parallel runs don't share a
     `.par` file.
   - The results JSON is rewritten after every run, so a long set that
     stops part way still keeps the runs that finished.
   - `--slices speedup` gives each configuration its own speed-up
     benchmark slice, from the start of week 286. The lengths are fixed
     in `ltcube_common.SPEEDUP_SLICE_DAYS`, sized from the full-file
     times (and the cost check for b0.5_p10) for about 5 minutes
     serially: 220 days for b1_p0, 27 and 38 for b1_p10 (z180, z105),
     29 and 31 for b0.5_p0, and 6 and 7 for b0.5_p10. Keep them fixed,
     since changing them changes the baseline.
   - Results go to a JSON file that records:
     - the environment (`$CONDA_DEFAULT_ENV`, `$CONDA_PREFIX`) and the
       `CREATOR` keyword of the output;
     - the CPU model;
     - the input file and its SHA-256;
     - the configuration and the timings;
     - whether the WSL keep-awake power request was held.
   - Timed runs go one at a time on an otherwise idle machine. A
     `--no-timing --jobs N` mode can produce gold-standard files in
     parallel when only the output matters.
2. **`bench_ltcube`: a C++ driver** (`src/test/bench_ltcube.cxx`, a
   CMake target that is built but not installed).
   - It mirrors `ExposureCube::createDataCube`: the same FT2 filter, and
     `setPhiBins` before the `LikeExposure` is built.
   - It times the FT2 read, `LikeExposure::load` and `writeFile`
     separately, so that the parallel part can be measured on its own.
   - It runs one configuration per process, because `CosineBinner`'s
     binning is process-wide static state.
   - It only builds in a development tree. The `load()` baseline
     therefore comes from the unmodified master build, and the 2.5.3
     release gets full-tool numbers only.
3. **`compare_ltcubes.py`: exact comparison of two ltcube files.**
   - Compares the `COSBINS`, `RA` and `DEC` columns of `EXPOSURE` and
     `WEIGHTED_EXPOSURE`.
   - Compares the binning keywords (`NSIDE`, `NBRBINS`, `COSMIN`,
     `THETABIN`, `PHIBINS`, `TSTART`, `TSTOP`, `ZENMAX`/`ZENMIN`), the
     `CTHETABOUNDS` table and the `GTI` extension.
   - Ignores `DATE`, `CREATOR`, `FILENAME`, `CHECKSUM` and `DATASUM`.
   - If the files are not identical, it reports for each HDU the number
     of differing bins and the maximum absolute and relative difference.
     That gives us what we need to decide whether a variation is
     acceptable.
   - `--data-only` compares against `bench_ltcube` output, which has no
     GTI extension. `--digest` prints the per-HDU `sha256:` hash and sum
     that the test-suite entries use.
4. **`cost_check.py`: the step 1 cost check.** It measures the per-row
   `load()` cost of each configuration, the fixed costs, and whether the
   FT2 read scales with the slice. From those it proposes slice lengths.
5. **`merge_ft2.py`: rebuilds the large FT2 input from the FSSC weekly
   files.** It copies the `SC_DATA` rows byte for byte, as `ftmerge`
   does. Going through astropy's table layer corrupted the logical
   `IN_SAA` column and dropped `TUNITn`.

### Tests

- **CppUnit, in `test_Likelihood` (`src/test/test.cxx`).** A new
  `test_LikeExposure_threads` builds a `LikeExposure` from
  `oneday_scData_0000.fits` at `binsz=4` (nside 16, 3,072 pixels, so it
  is fast).
  - It loads with 1 thread and with N threads, and compares both cubes
    in memory for exact equality.
  - It covers `phibins` 0 and 10, each with and without a zenith cut.
  - It never compares against a stored file, so it works the same on
    every platform.
  - It checks that a newly built `Exposure` reports `numThreads() == 1`,
    with `OMP_NUM_THREADS` set to something larger, so the
    single-thread default for other tools is tested.
  - It must restore the `CosineBinner` statics (`setPhiBins(0)`, and the
    binning) afterwards, because they are process-wide and other tests
    in the same executable depend on them.
- **`likelihood_test_suite` entries.**
  - Two new scripts: `scripts/test_ltcube.py` (`nthreads=1`) and
    `scripts/test_ltcube_threaded.py` (`nthreads=4`). Both run
    `gtltcube` on the same time slice of the large FT2 input, at
    `binsz=1`, `phibins=0`, `zmax=105`. Both use the same
    key, made from the gold standard. The threaded test uses a fixed 4
    threads rather than `nthreads=0`, so its nominal time doesn't depend
    on how many cores the machine has. Most development machines have at
    least 4.
  - **Slice size.** The slice must be large enough that the speed-up
    shows clearly, but no single test may take more than 1–2 minutes.
    Each run's time is roughly a fixed part (start-up, reading and
    filtering the FT2 file, writing the cube) plus a per-row part (the
    `load()` loop). Only the per-row part gets faster with threads. So
    we size the slice from the cost check in harness step 1:
    - Pick the number of rows that makes the serial (`nthreads=1`) run
      about 60–90 s.
    - The cost check measured 0.57 ms per row for b1_p0_z105, which gives
      105,000–157,000 rows. At 2,441 accepted rows a day, that is 43–65
      days of data.
    - The fixed part is about 0.6 s, so a 4-thread run that is 3× faster
      takes 20–30 s, and the speed-up is unmistakable.
    - The FT2 read doesn't shrink with the slice: CFITSIO scans the whole
      file. But at about 0.4 s it is only about 1% of the run, so no
      pre-cut FT2 file is needed.
  - **How the speed-up shows up.** The test output can't include
    timings, because it is compared against the key. The suite already
    reports each test's time against its nominal time, so the speed-up
    is read from the results table:
    - Both tests start with `NOMINAL_TIME` set to the baseline serial
      time.
    - After Stage 1, `test_ltcube` must stay within the usual 10% band.
      That shows the threading adds no overhead at one thread.
    - `test_ltcube_threaded` should come in well under its nominal
      time, which the suite shows in amber.
    - Once the speed-up is confirmed, set the threaded test's
      `NOMINAL_TIME` to the measured value, so a later loss of the
      speed-up shows up red.
    - The suite's time calibration is a single-thread CPU measurement.
      It doesn't account for core count or memory bandwidth, so expect
      the threaded nominal to transfer less well between machines.
  - The suite compares numbers with a 1% tolerance, which is too loose
    for this. So each test prints a SHA-256 of each HDU's `COSBINS`,
    prefixed `sha256:` so the token never parses as a number and must
    match exactly. Each test also prints per-HDU sums, so a failure
    shows how large the difference is.
  - The suite measures memory for the Python process only, and
    `gtltcube` runs as a child process. Add an opt-in module flag (for
    example `MEASURE_CHILDREN = True`) that makes the suite call
    `memory_usage(..., include_children=True)` for that test.
  - `NOMINAL_TIME` and `NOMINAL_MEMORY` come from the gold-standard
    runs.

### Monitoring at every step

Timing is watched at every step of the work order, not just at the
milestones. A change that shouldn't affect speed (step 0, for example)
can still slow the code down, and it is far easier to find at the step
that caused it.

- **Timing set.** All eight `binsz` × `phibins` × `zmax` configurations
  run through both `bench_ltcube` (FT2 read, `load()`, write) and
  `run_ltcube_matrix.py` (full tool). Each configuration uses its
  speed-up benchmark slice of about 5 minutes serially (see
  [Configuration matrix](#configuration-matrix)).
  - One serial pass of all eight takes about 40 minutes per runner per
    repeat.
  - After Stage 1, the set also runs at 1, 2, 4 and 8 threads. That is
    about 75 minutes per repeat, or about 4 hours with 3 repeats: an
    overnight run.
  - For quick checks at steps that shouldn't change speed, run a
    single repeat.
- **Full-file runs** of `b1_p0_z180` and `b1_p0_z105` happen only at the
  milestones: the baseline, after Stage 1 and after Stage 2. Each takes
  about 1.5–1.7 h serially. They are the production-scale check.
- **Every step:**
  - rerun the timing set and the likelihood test suite;
  - compare the output against the gold standard;
  - run `compare_runs.py` against the baseline, which checks peak
    memory, time and output in one table;
  - compare the timings against the baseline, and append them to a
    results log kept next to the gold standard: one JSON file per step,
    plus a summary table.
- **Pass criteria.**
  - A step that isn't meant to change speed must stay within the
    run-to-run spread measured at baseline. Use the spread from the 3
    repeats rather than a fixed percentage, since WSL2 timings are
    noisy.
  - With threading added, the `nthreads=1` timings must not be slower
    than baseline by more than that spread.
  - A slowdown outside the spread is investigated before the next step
    starts.
  - **Peak memory must not grow unnoticed.** Every run records its peak
    RSS, and `compare_runs.py` compares it with the baseline at every
    step, for timed and `--no-timing` runs alike. Peak RSS repeats to
    within 0.25 MB, so any increase over 1 MB is flagged and explained
    before the next step. Threaded runs are compared with the serial
    baseline, so the memory each extra thread costs shows up directly.
    Stage 1 should cost almost nothing per thread; Stage 2's row blocks
    will cost some, and the block-size sweep must report it.

### Work order

1. **Harness. Done 2026-11-13.** The harness pieces and the cost check
   described above are written, and nothing in the libraries changed.
   - The cost check replaced `ft2_10years_reduced.fits` with the data
     server's ten-year FT2 file.
   - It found that no pre-cut FT2 file is needed.
   - Its results are in
     [Configuration matrix](#configuration-matrix).
2. **Gold standard and baseline.**
   - **Serial full-file run. Done 2026-11-18.** Run the six
     configurations other than b0.5_p10 on the full file, one after
     another, with `run_ltcube_matrix.py --repeats 1`. It took 43.9 h.
     The results are in [Configuration matrix](#configuration-matrix).
     - The first two runs, b1_p0_z180 and b1_p0_z105, are the full-file
       gold standard.
     - All six check the cost check's estimates against real full-file
       times. They came in within −18% to +6%, so later estimates from
       short slices can be trusted.
     - Run the two b0.5_p10 configurations (47–54 h each) later, if they
       are still needed.
   - **Weekly gold standard.** Run all 8 configurations on week 286
     (chosen 2026-11-19), on unmodified master in `fermidev`. That
     takes about 16 minutes.
   - **Timing baseline.**
     - Add per-configuration slices to `run_ltcube_matrix.py`. Done
       2026-11-19 (`--slices speedup`).
     - Then run the timing set (3 repeats, both runners) on unmodified
       master, to get the full-tool and `load()` baselines. **Done
       2026-11-19.** The results are in
       `src/test/ltcube_bench/results/gs66-fafnir/baseline-bench.json`
       and `baseline-tool.json`. Medians of 3, with spread as
       (max − min) / median:

       | Config | Slice | `load()` (bench) | Full tool | Spread, bench / tool | Peak RSS |
       |--------|------:|-----------------:|----------:|---------------------:|---------:|
       | b1_p0_z180    | 220 d | 331.8 s | 334.9 s | 3.7% / 2.7% |  141 MB |
       | b1_p0_z105    | 220 d | 305.5 s | 299.9 s | 3.9% / 4.2% |  141 MB |
       | b1_p10_z180   |  27 d | 325.1 s | 309.2 s | 4.6% / 1.6% |  274 MB |
       | b1_p10_z105   |  38 d | 332.9 s | 325.2 s | 2.0% / 1.3% |  274 MB |
       | b0.5_p0_z180  |  29 d | 296.5 s | 302.1 s | 4.2% / 1.6% |  138 MB |
       | b0.5_p0_z105  |  31 d | 303.4 s | 308.0 s | 2.8% / 0.2% |  138 MB |
       | b0.5_p10_z180 |   6 d | 314.0 s | 317.9 s | 0.8% / 0.6% | 1038 MB |
       | b0.5_p10_z105 |   7 d | 303.9 s | 307.8 s | 0.5% / 0.4% | 1038 MB |

       - Every run took 295–337 s, so the slices hit the 5-minute
         target. `load()` is 99% of each run; the FT2 read is about
         0.45 s and the write 0.1–2.2 s.
       - The 3 repeats give bit-identical cubes, and bench and the full
         tool give identical cubes for every configuration.
       - The spread is up to 4.6% for the smaller cubes and under 1% for
         b0.5_p10. CPU time equals wall time in every run and the load
         average before each run was about 1, so the variation is in
         the CPU's speed (turbo, thermal or host activity), not waiting.
         On this laptop a step that shouldn't change speed can only be
         shown unchanged to within about 5%.
       - Compare bench with bench and tool with tool across steps.
         The bench and tool sets ran two hours apart, and since the
         reconfigure below, `bench_ltcube` uses the rebuilt build-tree
         libraries while `gtltcube` uses the installed ones. In
         b1_p10_z180, bench `load()` alone took longer than the whole
         tool.
     - Before it started, a reconfigure of `RelWithDebInfo` rebuilt
       `bench_ltcube` and the build-tree libraries from unchanged
       sources. The rebuilt `bench_ltcube` reproduces the week-286 gold
       standard exactly (b1_p0_z105 and b1_p10_z105 checked).
   - **Release check. Done 2026-11-19.** In `FT-2.5.3`, run the weekly
     gold standard again, full-tool only. Compare release against
     master. We expect them to be identical. If they are not, record the
     differences. Master stays the reference for the changed code.
     - All 8 week-286 cubes from 2.5.3 are identical to master's:
       `compare_ltcubes.py` found no difference in `EXPOSURE`,
       `WEIGHTED_EXPOSURE`, `CTHETABOUNDS` or `GTI`, and the `COSBINS`
       digests match. The results are in
       `src/test/ltcube_bench/results/gs66-fafnir/release-w286-ft253.json`.
     - The `CREATOR` keywords look the wrong way round: the master
       build writes `gtltcube Fermitools-2.4.0` and the 2.5.3 release
       writes `gtltcube HEAD`. The comparison ignores `CREATOR`, so this
       doesn't affect the result, but the version stamping is worth a
       look separately.
3. **Step 0. Done 2026-11-19.** Change `LikeExposure::m_timeCuts` and
   `m_gtis` to stored copies. Compare against the gold standard: the
   result must be identical.
   - `test_Likelihood`: OK, 45 tests.
   - Week 286, all 8 configurations (`step0-w286`): identical to the
     gold standard; peak RSS change −0.01 to +0.49 MB.
   - Timing set, one repeat each (`step0-bench`, `step0-tool`): output
     identical, peak RSS change at most ±0.21 MB. The full tool was
     within the baseline spread everywhere (−1.7% to +1.1%).
     `bench_ltcube` flagged b0.5_p10_z180 (+1.5%) and b0.5_p10_z105
     (+1.9%), all of it in `load()`, while the same configurations
     through `gtltcube` were at +0.4% and −0.4%.
   - A 3-repeat rerun of those two (`step0-bench-recheck`) gave −0.0%
     and −1.1%, so the flags were noise. A single repeat can't be
     judged against a spread from three: when a one-repeat check
     flags a slowdown, rerun that configuration with 3 repeats before
     looking for a cause.
4. **Test-suite entries. Done 2026-11-19.** Add `test_ltcube` with its
   key from the gold standard. The threaded variant is added in the next
   step, once `nthreads` exists.
   - The slice is 55 days from the start of week 286 (MET
     406685155.6320159 to 411437155.6320159), b1_p0_z105. The key was
     made with the 2.5.3 release (74 s there); master matches it.
   - `NOMINAL_TIME = 77` (75–78 s scaled, three runs), `NOMINAL_MEMORY
     = 151`.
   - gtltcube runs as a child process, so the suite didn't see its
     memory. The test now returns `{"child_max_memory": MB}` and the
     suite adds it. Two things that don't work:
     `memory_usage(include_children=True)` also counts
     `memory_profiler`'s sampler process (it added 35–1250 MB to every
     test), and `os.wait4` straight from the suite reports the suite's
     own peak (1512 MB), because a forked child's peak RSS starts from
     its parent's. The test starts gtltcube through a small fresh
     process, as the harness does.
   - Master's test-suite fixes (#160, #161) were merged into this branch
     first. Before that, six tests failed on line order and `test_eric`
     didn't run; with them all 15 tests pass.
5. **Stage 1. Done 2026-11-20.** Add `parallel_fill` with its exception
   handling, the `map_tools` OpenMP link, `Exposure::setNumThreads`
   (default 1), and the `nthreads` parameter (pfile, fhelp). Add the
   CppUnit test and `test_ltcube_threaded`. Compare against the gold
   standard at 1, 2, 4 and 8 threads, then benchmark.
   - `test_Likelihood`: OK, 46 tests. `test_LikeExposure_threads`
     compares 1 and 4 threads, for both cubes, with and without φ bins
     and a zenith cut, bit for bit; it also checks that
     `OMP_NUM_THREADS`-style process settings don't change the default
     of 1 thread. (Index `CosineBinner` with `.at(i)`: its
     `operator[](double)` takes cos θ, and an integer converts to it
     silently.)
   - Week 286 (`stage1-w286`, final code): all 32 cubes (8
     configurations × 1, 2, 4, 8 threads) identical to the gold
     standard. Peak RSS +0.07 to +0.88 MB, not growing with threads.
   - Speed-up benchmark, 3 repeats (`stage1-bench`, `stage1-tool`).
     Output identical everywhere. Speed-up against the baseline:

     | Config | bench 2 | bench 4 | bench 8 | tool 2 | tool 4 | tool 8 |
     |---|---|---|---|---|---|---|
     | b1_p0_z180 | 1.52× | 2.65× | 2.87× | 1.55× | 2.69× | 2.97× |
     | b1_p0_z105 | 1.56× | 2.58× | 2.70× | 1.55× | 2.54× | 2.82× |
     | b1_p10_z180 | 1.60× | 2.91× | 3.65× | 1.51× | 2.76× | 3.57× |
     | b1_p10_z105 | 1.59× | 2.69× | 3.10× | 1.53× | 2.60× | 2.98× |
     | b0.5_p0_z180 | 1.32× | 1.99× | 2.12× | 1.27× | 1.94× | 2.16× |
     | b0.5_p0_z105 | 1.41× | 2.22× | 2.38× | 1.37× | 2.15× | 2.36× |
     | b0.5_p10_z180 | 1.41× | 2.26× | 2.97× | 1.31× | 2.02× | 2.71× |
     | b0.5_p10_z105 | 1.45× | 2.14× | 2.55× | 1.26× | 1.99× | 2.49× |

     The tool tracks `bench_ltcube`, so `load()` is still nearly all of
     the run time. Scaling from 4 to 8 threads is weak for no-φ cubes
     and for 0.5° (b0.5_p0: 2.0× → 2.1×), which fits the
     memory-bandwidth limit expected in
     [Expected cost and limits](#expected-cost-and-limits).
   - Memory: peak RSS change +0.0 to +0.4 MB at every thread count
     (≤0.3%), against cubes of 139–1035 MB. The threads' stacks are
     mostly untouched and each thread's state is one `Filler` copy, so
     there is nothing to reduce.
   - **One-thread slowdown, found and fixed.** The benchmark first ran
     with the region kept for one thread (`if(nthreads > 1)`), and one
     thread was 2–18% slower than the baseline, most on the cheap no-φ
     configurations; user CPU time rose the same amount on a quiet
     machine. Skipping the region for one thread fixes it. Because
     sequential runs here drift by ±5%, the fix was confirmed with an
     interleaved run (5 shuffled rounds, one-third slices, user CPU
     time), against a build with no OpenMP in `map_tools`:

     | Variant | b0.5_p0_z180 | b1_p0_z180 |
     |---|---|---|
     | no OpenMP (as baseline) | 105.3 s | 110.9 s |
     | region on one thread (first run) | +6.6% | +10.5% |
     | serial loop when nthreads ≤ 1 (final) | −0.0% | −0.1% |
     | serial and threaded in separate functions | +0.3% | +4.4% |

     The 2–8 thread rows above come from the first run; the threaded
     path didn't change apart from dropping the now-redundant `if`
     clause. Lesson for later steps: judge a few-percent difference by
     an interleaved A/B run, not by two sequential runs.
   - Test suite: all 16 tests pass. `test_ltcube` 79.8 s against 78.1 s
     nominal (it was 89.9 s before the fix). `test_ltcube_threaded`
     (4 threads) `NOMINAL_TIME = 29`, `NOMINAL_MEMORY = 152`, so 2.7×
     on the suite slice. The two tests' memory varies 145–161 MB between
     suite runs; that is the suite process's share, the same for both.
6. **Decide on Stage 2.** Suggested rule: go ahead if, at 8 threads,
   Stage 1's `load()` speedup is below 4× in any configuration, and
   `load()` is still most of the full tool's time. If FT2 reading or
   FITS writing dominates instead, Stage 2 won't help, and that serial
   part is the next target.
7. **Stage 2. Done 2026-11-20.**
   - Add `fill_block` and the `LikeExposure::load` changes.
   - Sweep the block sizes and fix the chosen one as `s_blockSize`.
   - Compare against the gold standard, then benchmark.
   - Decided to go ahead (step 6: Stage 1
     `load()` was below 4× at 8 threads everywhere, and `load()` was
     nearly all the run time).
   - `fill_block` reuses `Filler`: the pre-pass builds one `Filler` per
     row with the same constructor arguments as `fill`/`fill_zenith`,
     and a new const `Filler::fill_pixel` bins one pixel into both
     cubes from one geometry calculation. So the arithmetic is the
     existing code, not a rewrite. The weighted cube's `total()`/`lost()`
     are kept too. With one thread there is no OpenMP region (the
     Stage 1 lesson). `LikeExposure::setBlockSize` (API only, default
     `s_blockSize`) and `bench_ltcube blocksize=` are for the sweep.
   - `test_Likelihood`: OK, 47 tests. New `test_Exposure_fill_block`:
     300 FT2 rows through `fill`/`fill_zenith` row by row against
     `fill_block` at block sizes 1, 7 and 300 and 1 and 4 threads, both
     cubes bit for bit, φ bins and zenith cut on and off; a mismatched
     weighted cube is refused. `test_LikeExposure_threads` also varies
     the block size.
   - Week 286 (`stage2-w286`, block 256): all 32 cubes identical to the
     gold standard; peak RSS +0.08 to +0.87 MB.
   - Block-size sweep, interleaved (3 shuffled rounds, 1/6 of each
     speed-up slice, `bench_ltcube`). `load()` median, speed-up against
     a build without OpenMP (≈ the baseline); Stage 1 for comparison:

     | Config | Stage 1, 8 thr | Stage 2, 1 thr | Stage 2, 8 thr, block 128 / 256 / 512 / 1024 / 4096 |
     |---|---|---|---|
     | b1_p0_z180 | 3.09× | 1.41–1.47× | 6.41 / 6.33 / 6.53 / 7.07 / 7.29× |
     | b0.5_p0_z180 | 2.05× | 2.56–2.63× | 12.40 / 13.56 / 13.44 / 13.95 / 14.01× |
     | b1_p10_z180 | 3.72× | 2.47–2.83× | 12.66 / 14.43 / 15.47 / 16.17 / 16.36× |
     | b0.5_p10_z180 | 3.02× | 2.82–3.19× | 14.56 / 16.74 / 17.95 / 17.48 / 18.67× |

     Stage 2 is faster than the baseline even on one thread: the row
     geometry is computed once for both cubes, and a pixel's bins stay
     in cache through the block. Larger blocks were better, 4096 best
     or within noise of it. Peak RSS unchanged.
   - Larger blocks (`sweep2`, results/gs66-fafnir/sweep2.json, 1024–16384,
     3 rounds): flat from 1024 to
     4096; at 8 threads 8192 and 16384 are 3–9% slower than 4096, which
     fits the row list (about 176 B a row in the pixel loop: 1.4 MB at
     8192) outgrowing this laptop's 1.25 MB L2. (The b0.5_p10 slice has
     only 2452 intervals, so its sizes above 2048 are one block and say
     nothing.) 2048 against 4096 (`sweep3`, results/gs66-fafnir/sweep3.json,
     4 rounds, b1_p0 and b1_p10):
     within noise (8 threads: −3% and +4%; 1 thread: within 1%).
   - **Block size 2048** (`s_blockSize`): the smallest within noise of
     the best, and its 360 KB row list fits the L2 of every machine in
     [Still open](#still-open). To be confirmed on the 256 KB-L2
     machines (step 10).
   - Loop schedule (`schedcheck`, results/gs66-fafnir/schedcheck.json,
     block 2048, 8 threads, 4 rounds; `ab_sweep.py`'s first real run).
     `load()` median:

     | Build / schedule | b1_p0_z180 | b1_p10_z180 |
     |---|---|---|
     | compiled `schedule(static)` (before the option) | 7.72 s | 3.34 s |
     | `schedule(runtime)`, static | 7.78 s (+1%) | 3.54 s (+6%) |
     | `schedule(runtime)`, dynamic,64 | 7.11 s (−8%) | 3.35 s (0%) |
     | `schedule(runtime)`, guided | 7.16 s (−7%) | 3.41 s (+2%) |

     Choosing the schedule at run time costs up to about 6% (about twice
     the noise), probably because gcc compiles a runtime-scheduled loop
     into a `GOMP_loop_runtime_next` loop with a less optimized inner
     loop. `dynamic,64` is best or tied even on this non-hybrid CPU
     (cores run at different speeds under turbo and WSL placement), so
     it is the front-runner. Whatever is chosen gets compiled in (step
     11); the runtime option is for measuring only. One thread is
     unaffected (+0.6%).
   - Final code (block 2048, schedule option): `test_Likelihood` OK, 47
     tests, also with `MAP_TOOLS_EXPOSURE_SCHEDULE=dynamic,64` and
     `guided`. Week 286 (`stage2-w286`, and `stage2-w286-dyn64` with
     `dynamic,64`): all 32 cubes identical to the gold standard in both;
     peak RSS +0.13 to +0.79 MB. Test suite: all 16 pass;
     `test_ltcube` 51.5 s (nominal 77, Stage 1 80.8 scaled),
     `test_ltcube_threaded` 15.2 s (nominal 29). Nominals now 49 and 14;
     `NOMINAL_MEMORY` unchanged (145 and 152 MB measured).
   - Speed-up benchmark, 3 repeats (`stage2-bench`, `stage2-tool`,
     committed code, compiled-in default schedule `static`, block 2048).
     Output identical to the baseline everywhere. Speed-up of the whole
     run against the baseline (serial, no OpenMP):

     | Config | bench 1 | bench 2 | bench 4 | bench 8 | tool 1 | tool 2 | tool 4 | tool 8 |
     |---|---|---|---|---|---|---|---|---|
     | b1_p0_z180 | 1.43× | 2.70× | 4.51× | 6.31× | 1.44× | 2.74× | 4.54× | 6.37× |
     | b1_p0_z105 | 1.52× | 2.91× | 4.84× | 6.69× | 1.50× | 2.86× | 4.76× | 6.62× |
     | b1_p10_z180 | 2.77× | 5.05× | 8.75× | 12.75× | 2.63× | 4.79× | 8.18× | 12.08× |
     | b1_p10_z105 | 2.58× | 4.79× | 8.35× | 12.02× | 2.53× | 4.70× | 7.99× | 11.70× |
     | b0.5_p0_z180 | 2.43× | 4.52× | 7.49× | 10.66× | 2.48× | 4.58× | 7.59× | 10.99× |
     | b0.5_p0_z105 | 2.68× | 5.04× | 8.27× | 11.84× | 2.71× | 5.08× | 8.51× | 12.12× |
     | b0.5_p10_z180 | 2.93× | 5.62× | 9.63× | 13.35× | 2.95× | 5.59× | 9.55× | 13.53× |
     | b0.5_p10_z105 | 3.16× | 5.95× | 10.28× | 14.24× | 3.15× | 5.95× | 10.03× | 13.68× |

     Against Stage 1 at 8 threads (tool): 2.1–2.4× for b1_p0, 3.4–3.9×
     for b1_p10, 5.0–5.5× for 0.5°. The weakest case, b1_p0 (no φ, 1°),
     still scales 4.5× → 6.3× from 4 to 8 threads, where Stage 1 went
     2.7× → 3.0×. One thread is 1.4–3.2× faster than the baseline, so
     users who never set `nthreads` gain too. The 8-thread wall time is
     22–53 s, against 297–335 s serial.
   - Memory: `bench_ltcube` peak RSS −0.1 to +0.25 MB everywhere.
     `gtltcube` was flagged: +1.7 to +2.3 MB in every row, independent
     of configuration and threads. Not from the Stage 2 code: running
     the same `gtltcube` binary on the b1_p0_z180 slice at 8 threads
     with the Stage 1 and the Stage 2 `libLikelihood.so` (via
     `LD_LIBRARY_PATH`, two runs each) gave 141.4–141.8 MiB for both,
     the baseline's value. The offset showed up only inside the
     benchmark run; not looked into further.
   - `sweep2.json` and `sweep3.json` were run with the earlier `sweep.py`
     and converted to `ab_sweep.py`'s format (`ab_sweep.py report` reads
     them; Stage 1 is called `v1` in the originals). Their `stage2` is the
     code before the block-2048 default and the schedule option. The first
     sweep (block 128–4096, table above) was lost with `/tmp` in the WSL
     crash; only the table is left.
   - `ab_sweep.py build` needed two fixes found on its first real run:
     restored files kept their old mtime, so make didn't rebuild them,
     and a stale CMake configuration then built "stage1" without OpenMP.
     It now touches restored files and checks every saved build's
     OpenMP setting and that the builds differ.
   - **Build environment reconfigured (2026-11-23).** The
     `RelWithDebInfo` cache installed into `fermidev` but still found
     cfitsio, curl, Python and SWIG in an older `fermi-dev` environment
     (SWIG 4.5.0, cfitsio 4.6.4, curl 8.21.0, Python 3.12.13), and the
     installed binaries had `envs/fermi-dev/lib` in their RUNPATH. All
     the results above, baseline included, were built that way. A fresh
     configure against `fermidev` failed: its SWIG was 4.0.2, below the
     recipe's `swig>=4.1`, and can't parse `[[nodiscard]]`
     (`optimizers/Parameter.h`). SWIG 4.5.0 was installed into `fermidev`
     and the build redone from scratch (same options: Linux toolchain
     file, system gcc 13, RelWithDebInfo, `BUILD_TESTS=ON`). After it:
     no `fermi-dev` path in the cache, build files or installed RUNPATHs;
     `test_Likelihood` OK (47 tests); week 286 (`reconf-w286`): all 32
     cubes identical to the gold standard; test suite all 16 pass
     (`test_ltcube` 51.2 s, `test_ltcube_threaded` 15.1 s). gtltcube
     still warns that the CFITSIO header (4.6.2) and library (4.6.3)
     differ: conda-forge's cfitsio 4.6.3 package ships a header that
     says 4.6.2. Harmless. The `ab_sweep.py` variants were rebuilt.
   - Timing after the reconfigure (`reconf-ab`, 1/6 slices, 3 rounds,
     block 2048, static). `load()` median, new build against the same
     case in the earlier sweeps (`schedcheck`, `sweep2`, `sweep3`):

     | Config | no OpenMP | Stage 2, 1 thr | Stage 2, 8 thr | speed-up at 8 thr |
     |---|---|---|---|---|
     | b1_p0_z180 | 55.3 s (58.2–60.5) | 38.2 s (38.7–39.5) | 8.01 s (7.69–7.78) | 6.9× (7.7–7.9×) |
     | b1_p10_z180 | 49.9 s (52.7–56.9) | 18.9 s (19.3–19.5) | 3.19 s (3.34–3.62) | 15.6× (15.2–17.0×) |
     | b0.5_p0_z180 | 49.6 s | 19.9 s | 3.68 s | 13.5× (about 14× in sweep 1) |
     | b0.5_p10_z180 | 51.6 s (52.4) | 17.3 s (17.8, block 4096) | 3.34 s (3.08, block 4096) | 15.4× (17.0×, block 4096) |

     Stage 1 at 8 threads: 2.1–3.6× (before: 2.6–3.2×). The Stage 2
     times are within −12% to +8% of the earlier runs, the size of the
     day-to-day drift on this laptop, and the serial build is 2–9%
     faster. No sign that the environment change moved anything, so
     the full rerun of the baseline and the Stage 2 benchmark was not
     done. The speed-ups in this step may be up to about 10% high
     against a baseline built now; step 11 takes its numbers from the
     step 10 runs, which use the new environment.
8. **Documentation.** Update `../architecture/exposure-and-livetime.md`,
   the known-issues index, `gtltcube.txt` (fhelp) and the release
   notes. Record the `healpix` φ-index bug from
   [Exceptions](#exceptions).
   - **In progress (2026-11-24).** Following
     `docs/architecture/doc-update-prompt.md` in each repository:
     - map_tools `doc/architecture/README.md`: `fill_block`,
       `setNumThreads`, a *Threading* section (determinism, thread
       count, the one-thread path, the schedule option, exceptions),
       `MAP_TOOLS_EXPOSURE_SCHEDULE` and `OMP_NUM_THREADS` under
       environment variables, the OpenMP link, where the threaded fill
       is tested, and threading gotchas.
     - Likelihood: `exposure-and-livetime.md` (blocked `load()`,
       `nthreads`, a gotcha on the default of 1 thread), `README.md`
       (OpenMP is now a real dependency through map_tools, only
       `gtltcube` is parallel, `bench_ltcube` and `ltcube_bench/`, the
       new tests and suite scripts), `tools.md` (`nthreads`).
     - healpix `doc/architecture/README.md`: the φ-index gotcha
       (healpix-19), a note on filling cells from several threads, and
       the loop order in the livetime-cube data flow.
     - ScienceTools `docs/architecture/known-issues.md`: Likelihood-27
       removed (fixed in step 0), Likelihood-39 no longer mentions
       OpenMP, healpix-19 added, counts updated; `README.md`'s Likelihood
       row no longer says it isn't parallel.
     - `gtltcube.txt` (fhelp): the `nthreads` text from step 5 is still
       accurate; tuning advice waits for step 11.
     - Release notes: done in step 11.
9. **Get ready for other machines.** Every machine has to run the same
   committed code.
   - Fix `s_blockSize` from this laptop's sweeps.
   - The loop schedule is selectable for benchmarking:
     `MAP_TOOLS_EXPOSURE_SCHEDULE` = `static` (default, also when
     unset), `dynamic,N` or `guided,N`, read by `map_tools::Exposure`.
     The loops use `schedule(runtime)` with that schedule set on the
     calling thread around each region and restored afterwards. (Plain
     `OMP_SCHEDULE` wasn't used: when it is unset, libgomp defaults to
     `dynamic,1`.) Checked: the runtime selection itself costs up to
     about 6% (see step 7), so it is for the measurements only.
   - Gold check and test suite on this laptop, then commit, and record
     the commits in [Revert points](#revert-points).
   - **Done 2026-11-24:**
     - The harness runs on macOS as well as Linux (`.dylib` and
       `DYLD_LIBRARY_PATH`, the Mach host statistics for background
       load, `ru_maxrss` in bytes, `caffeinate`, Apple silicon's
       performance-core count in the default thread list). Checked on
       Linux only (a full `ab_sweep.py build` and a trial run); the first
       Mac run is its test. `ab_sweep.py build` now checks map_tools'
       `Exposure.cxx.o` for OpenMP calls instead of the library's symbol
       names, which are compiler-specific (and other code in
       `libLikelihood` calls OpenMP too).
     - `gold_check.py` replaces the hand-run gold check: threaded cubes
       must equal the 1-thread cube from the same build everywhere;
       equality with the gold standard is required on x86-64 Linux and
       reported elsewhere, because another CPU or compiler can round
       differently for reasons unrelated to threading.
     - `src/test/ltcube_bench/TESTING.md`: instructions for a tester
       starting from a clean machine (macOS on Apple silicon, with Linux
       notes).
     - Gold cubes for testers: the six cubes other than b0.5_p10 with
       their manifests, 324 MB as `ltcube_w286_gold.tar.gz` (kept in
       `~/ltcube_ab/handoff/` on the development laptop). The FT2 inputs
       are public weekly files the tester downloads.
     - Testers clone ScienceTools' `ltcube-threading` branch with its
       submodules, so the umbrella's submodule pointers are committed
       last, after every package commit, and then everything is pushed.
10. **Run on other machines**, in this order (see
    [Still open](#still-open) for the machines' cache layouts). Stop
    after the first three unless they disagree. **The results and the
    findings so far are recorded in
    [`src/test/ltcube_bench/results/README.md`](../../src/test/ltcube_bench/results/README.md)**,
    updated after every machine; read its setup lessons before starting
    on a machine.

    | # | Machine | Question it answers |
    |---|---|---|
    | 1 | Core Ultra 7 165U | hybrid cores at 15 W, like current laptops: which schedule |
    | 2 | i7-10750H | 256 KB L2: is the block size still right |
    | 3 | Ryzen 7 3700X | AMD cache layout; native Linux, so a check on WSL noise |
    | 4 | i5-8250U | the low end (6 MB L3): only if 2 suggests a smaller block |
    | 5 | i9-14900KF | scaling past 8 threads: only if we want a default that uses every core |
    | 6 | i9 9th/10th gen | same design as the 10750H: probably not needed |
    | M | Apple M4 (external tester) | arm64 and clang: output exactness on another CPU and compiler; Apple's performance/efficiency cores: which schedule. Runs in parallel with the others, following `TESTING.md` |

    On each machine:
    1. Build the `ltcube-threading` branches of `map_tools`,
       `Likelihood` and `fermitools-fhelp` in a `fermidev` environment
       (`conda activate fermidev`, then `source recipe/activate.sh`).
       Check that `RelWithDebInfo/CMakeCache.txt` points at that
       environment and not at an old one: `grep -c <old env name>
       RelWithDebInfo/CMakeCache.txt` should print 0, because the
       install prefix can be right while libraries and SWIG are still
       found in another environment. The environment needs
       `swig>=4.1` (see `recipe/meta.yaml`).
    2. Record the CPU: `lscpu > results/<host>/lscpu.txt` in
       `src/test/ltcube_bench`. On Linux, also record the glibc version
       (`ldd --version | head -1`) in `results/<host>/notes.txt`. The
       gold cubes were made with glibc 2.39; with another version a few
       phi bins can move (see step 5).
    3. Get the inputs. For `ab_sweep.py` at its default `--fraction 6`,
       the FSSC weekly FT2 files w286–w291 merged with `merge_ft2.py`
       are enough; pass the result with `--scfile`. For the gold check,
       the week-286 FT2 file and the `outref/ltcube_w286/` gold cubes
       (the b0.5_p10 cubes are about 690 MB each and can be left out).
    4. Make the machine quiet: close other programs (under WSL, the
       Windows ones too: `ab_sweep.py` can't see Windows load). On the
       Ryzen, `docker pause` every container except the mail server, and
       `docker unpause` them afterwards.
    5. Gold check, about 15 minutes:
       `run_ltcube_matrix.py --no-timing --nthreads 1 2 4 <cores>
       --scfile <w286 FT2> --tag w286 --outdir <dir>`, then
       `compare_ltcubes.py` against each gold cube. All must be
       identical. A difference is a hard stop: report it. One
       exception: if the threaded cubes all match the 1-thread cube,
       only the gold comparison fails, and glibc isn't 2.39, run the
       unthreaded 2.5.3 release (`FT-2.5.3` environment) on each
       configuration that differs. Use the `command` in that
       configuration's `_t1.manifest.json` without `nthreads=1`, with a
       new `outfile`. If `compare_ltcubes.py` finds the release cube
       identical to this build's 1-thread cube, the platform causes the
       difference: note it and carry on (machine 2, glibc 2.31).
    6. Sweep, about 1.5 hours (longer with several schedules):
       `ab_sweep.py build`, then
       `ab_sweep.py run --tag blocksweep --scfile <merged FT2>`,
       adding `--schedules static dynamic,64 guided` on the hybrid
       machines (165U, 14900KF). After a crash, rerun the same command
       with `--resume`.
    7. `ab_sweep.py report results/<host>/blocksweep.json`; check the
       background-load line. Then `pool_sweep.py results/<host>/blocksweep.json
       > results/<host>/blocksweep-pooled.txt`, and add the machine to
       `results/README.md`. Commit `results/` when asked.

    Under WSL, pass `--threads` explicitly to `gold_check.py` and
    `ab_sweep.py run`: WSL reports the vCPUs as SMT pairs, so the
    default thread lists are wrong (see the results README).

    - **Done 2026-12-03: machine 1 (165U, host `CS-D-3003133`).** Gold
      check at 1, 2, 8 and 14 threads: all identical, also to the gold
      cubes. Sweep at 1, 8, 12 and 14 threads with three schedules
      (540 runs, 3 h 34 min). Block 2048 holds (best serial, within
      noise threaded); `dynamic,64` is 4–6% faster than static at every
      thread count; 12 threads is about 3.5× one thread and 14 adds
      nothing. Stage 1 collapses above 8 threads (b1_p0 at 14 threads:
      1,635 s against 80 s serial), the blocked loop doesn't. Details in
      the results README.
    - **Done 2026-12-04: machine 2 (10750H, host `Lossend`).** Gold
      check at 1, 2, 6, 8 and 12 threads: every threaded cube identical
      to the 1-thread cube. b1_p10_z180 and b1_p10_z105 differ from the
      gold cubes in 8 phi bins, and the unthreaded 2.5.3 release gives
      the same cube on this machine, so the cause is the platform
      (glibc 2.31 suspected), not the threading. Sweep at 1, 6, 8 and 12
      threads with `static` and `dynamic,64` (396 runs, 1 h 59 min).
      Block 2048 holds with a 256 KB L2 (every size within about 2% at
      1 thread, 4% threaded), so machine 4 is skipped. `dynamic,64` is
      4–10% faster than static here too. `current` at 1 thread is
      1.6–2.8× faster than `noomp`; 12 threads is about 5× one thread.
      Stage 1 levels off above 8 threads, about 3× slower than the
      blocked loop, without the 165U's collapse. The first sweep here
      timed the installed library for every variant (conda-forge's
      RPATH beats `LD_LIBRARY_PATH`); `ab_sweep.py` now preloads each
      variant's library and checks it, and the sweep was rerun. Details
      in the results README.
    - **Done 2026-12-14: machine M (two Apple M4 Pro Macs, hosts
      `Jims-MacBook-Pro` and `gs66-glcorps`, external tester).** Gold
      check at 1, 2, 4, 8 and 12 threads: every threaded cube identical
      to the 1-thread cube; four configurations differ from gold
      (arm64/clang). The 2.5.3 release gives the same cubes as this
      build there (run 2026-12-15 on `gs66-glcorps`), so the platform
      causes the difference. Sweep at 1, 8 and 12 threads with three
      schedules. Block size flat; `dynamic,64` 1–4%
      faster than static; 12 threads (all cores) 8.6–8.9× one thread.
      Stage 1 slows from 8 to 12 threads natively too.
    - **Done 2026-12-14: machine 3 (Ryzen 7 3700X, host `triad`), native
      Ubuntu 24.04.** Gold check at 1, 2, 4 and 8 threads: identical to
      gold. Sweep at 1 and 8 threads, static only. Block size flat; 8
      threads 5.7–6.6× one thread. Machines 4–6 skipped: the machines
      agree. `dynamic,64` and 16 threads were checked in step 11.
11. **Decide from the other machines: defaults, and tuning guidance.**
    Decisions (2026-12-14), from the conclusions in the results README:
    block size stays 2048 and internal; `fill_block` compiles in
    `schedule(dynamic,64)` and `MAP_TOOLS_EXPOSURE_SCHEDULE` is removed
    (the per-row `parallel_fill` keeps `schedule(static)`); no new
    parameters; `nthreads` stays 1 by default, with guidance (cores
    including E-cores; SMT optional; measured speed-ups by machine class)
    in `gtltcube.txt` and `../architecture/exposure-and-livetime.md`.
    - **Checked on this laptop (2026-12-15):** `test_map_tools` OK,
      `test_Likelihood` OK (47 tests), regression suite all 16 pass
      (`test_ltcube` 52.0 s, `test_ltcube_threaded` 14.7 s). Week 286
      (`step11-w286`) at 1, 2 and 8 threads: all 8 configurations
      identical to each other and to the gold cubes. Interleaved A/B at
      8 threads (`step11-ab`, 5 rounds) against the previous build with
      the runtime schedule: cubes identical; the compiled-in build is
      as fast as the runtime `dynamic,64` (geometric mean 0.998) and
      3.9% faster than the runtime `static`, the old default. The
      expected gain from dropping the runtime selection itself didn't
      show beyond the run-to-run noise (about ±10% between rounds).
    - **Checked on machine 3, the Ryzen (2026-12-15)**, from a fresh
      clone of ScienceTools `e12c4f63` (`triad/step11-*`): week 286 at
      1, 2, 4, 8 and 16 threads identical to each other and to gold.
      Interleaved A/B at 8 and 16 threads (5 rounds): cubes identical;
      compiled-in / runtime `dynamic,64` 1.000 at 8 threads and 1.008 at
      16; runtime `static` 1.138 and 1.112, the largest static penalty
      measured, which confirms `dynamic,64` on AMD without P/E cores.
      Sweep at 1, 8 and 16 threads: block size flat (within 1.5%, so
      2048 stays); 8 threads 7.5×, 16 threads 9.5–10.8× one thread (SMT
      +35%). The guidance now recommends every logical CPU on your own
      machine (`nthreads=0`): SMT helped on both non-hybrid machines
      with it (+25%, +35%) and never slowed the fill.
    - **Release notes done 2026-12-15:** ScienceTools
      `docs/release-notes/ltcube-threading.md`.
    - **Defaults.** Pick values that are good on every machine tested,
      not the best on one: the block size (the smallest within about 2%
      of the best everywhere, so the row list stays in L2 on small-cache
      machines) and the schedule. `nthreads` stays 1 by default (see
      [Controlling the thread count](#controlling-the-thread-count)),
      but the guidance says what to set it to.
    - **What users can change.** For each knob, decide from the spread
      across machines whether tuning it is worth exposing:
      - `nthreads` (already a hidden `gtltcube` parameter);
      - block size: today an API setter only. If some machines gain
        more than a few percent from a non-default size, add a hidden
        `gtltcube` parameter (0 = default); otherwise keep it internal;
      - schedule: today the benchmarking variable, which itself costs up
        to about 6% (step 7). Compile the chosen schedule in
        (`schedule(dynamic,64)` is the front-runner) and drop the
        variable. If different machines want different schedules,
        compile in the one or two that matter and pick between them with
        a hidden parameter, not `schedule(runtime)`.
    - **Guidance for users**, from the measurements, in terms of what
      users know about their machine (core count, P/E cores, laptop or
      desktop), not cache sizes alone. For example:
      - how many threads to ask for: physical cores, not SMT threads;
        on hybrid CPUs, whether P cores only or all cores is faster;
        where adding threads stops helping (memory bandwidth), with
        the measured speed-ups per machine class;
      - when a different block size or schedule helps, and by how much;
      - laptops on battery or with a low power limit (165U) sustain
        lower clock speeds with every core busy, so the speed-up is
        smaller than the core count suggests;
      - on shared machines (batch nodes, servers), stay within the cores
        you were given;
      - the output is identical for every setting, so none of this
        affects results.
    - **Where it goes:** `gtltcube.txt` (fhelp) for the parameters and a
      short version of the guidance; `../architecture/exposure-and-livetime.md`
      for the reasons and the measured table; the release notes for the
      new parameters. Update the docs from step 8 to match.

### Revert points

Each step's commits, on the `ltcube-threading` branch of each repo. (healpix
and the ScienceTools umbrella got the branch in step 8.) To
go back to the state after a step, check out these commits in all the
repos listed for it (and the matching earlier ones for repos it didn't
touch).

The last commit on ScienceTools' branch updates the submodule pointers to
the commits below. It comes after this table's last entry, so it isn't
listed; it is the branch head when this was written.

| Step | Repo | Commit |
|---|---|---|
| 0 (`LikeExposure` copies) | Likelihood | `cce2d5c5` |
| merge of master (#160, #161) | Likelihood | `6da05bae` |
| 4 (`test_ltcube`) | Likelihood | `90828b9c` |
| 5 (Stage 1) | map_tools | `4e4d2c4631d79aac6dbcf92658ff2f997987f815` |
| 5 (Stage 1) | fermitools-fhelp | `76939e86297c2f6ce3cf406be1da41d7ac3e596f` |
| 5 (Stage 1) | Likelihood | `672ef127846d115802bdab037c832e299a4d046c` |
| 7 (Stage 2) | map_tools | `23a41db74be5028a6a2098bc41670a5105461fe1` |
| 7 (Stage 2) | Likelihood | `7ba316a541ba7758ce591ef5e3409accd880275b` |
| 8 (docs) | healpix | `88f293155e242fc02b360487f8c1c2e4a2436a7a` |
| 8 (docs) | map_tools | `b4a1f0e5eaa111db3f5bf0a602d50143dbb61fb3` |
| 8 (docs) | Likelihood | `15c5dce9d0ecafca5167e8fec29c11b07f334486` |
| 8 (docs) | ScienceTools | `5ba5c7cd5464537a08e176442c76cf549e659812` |
| 9 (harness on macOS, tester guide) | Likelihood | `b6f611a4c91105e5d3d4accf83fb75372448aff0` |
| 9 (merge of origin/master) | ScienceTools | `9655cdc78ba38e01528ef879eefeb383b3469b52` |

### Still open

- **Other machines for benchmarking.** Most `gtltcube` runs happen on
  users' own laptops and workstations, not on clusters, so the
  development laptop is representative and its results are the main
  ones. The block size and the thread schedule still depend on the
  cache and core layout, so run `ab_sweep.py` (block-size sweep) and the
  week-286 gold check on these, all available to us:

  | Machine | Cores | L2 per core | L3 | Tests | OS |
  |---|---|---|---|---|---|
  | i7-10750H | 6 | 256 KB | 12 MB | small L2 | WSL |
  | i5-8250U | 4 | 256 KB | 6 MB | small L2 and L3 | WSL |
  | i9 9th/10th gen | 8 | 256 KB | 16 MB | small L2, more cores | WSL |
  | Ryzen 7 3700X | 8 | 512 KB | 2 × 16 MB | AMD, split L3 | native Ubuntu; a live server (Docker: Minecraft, websites) |
  | Core Ultra 7 165U | 2P + 8E + 2LP-E | 2 MB (P), 2 MB per 4 E | 12 MB | hybrid, 15 W | WSL |
  | i9-14900KF | 8P + 16E | 2 MB (P), 4 MB per 4 E | 36 MB | hybrid desktop | WSL |

  The cache sizes are from the specifications; check them with `lscpu`.
  The Ryzen's containers add load and compete for cores, L3 and memory
  bandwidth. They are low traffic and can be paused for a run
  (`docker pause`), apart from the mail server, which stays up.
  `ab_sweep.py report` leaves out runs during which other processes
  used more than half a core.
  On the two hybrid machines, `schedule(static)` gives E-core threads
  the same share of pixels as P-core threads, so the P cores may wait. A
  dynamic or guided schedule can't change the output (each pixel is
  still done by one thread, rows in order); compare them there.
- **arm64 bit-identity check. Settled 2026-12-15.** On two Apple M4 Pro
  Macs, threaded and 1-thread cubes are identical, and the 2.5.3 release
  gives the same cubes as this build. Four configurations differ from
  the x86-64 gold standard, for both the release and this build (step
  10, machine M).
- **Which files to upload.**
  - The 1.5 GB ten-year FT2 file is needed by anyone running the
    harness. It could also be fetched from the data server or rebuilt
    from the weekly files.
  - The gold-standard cubes are small for the weekly gold standard,
    apart from the b0.5_p10 cubes at about 690 MB each. The two
    full-file b1_p0 cubes are 16.5 MB each.
  - The test-suite keys are hashes in `key_data/` and need no FITS file.
  - Step 2 showed that 2.5.3 and master give identical output on week
    286, so anyone can regenerate the weekly gold standard by running
    the harness in a 2.5.3 environment. The upload might then only need
    the FT2 files and the small manifests.

  Decide when the list is complete.
- **Thread defaults for other tools.** They stay at one thread for now.
  Review them once we've looked at how each is used.
