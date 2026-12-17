"""test_ltcube with nthreads=4.

Same slice, parameters and key contents as test_ltcube (the output must
be identical for any thread count), so a fixed 4 threads rather than
nthreads=0 keeps the nominal time independent of the core count. See
scripts/test_ltcube.py and doc/proposals/ltcube-pixel-threading.md.

Read the speed-up from the results table: this test against
test_ltcube. Only run_gtltcube is imported, so the suite doesn't find
and run test_ltcube a second time here.
"""

from scripts.test_ltcube import run_gtltcube

NOMINAL_MEMORY = 152
NOMINAL_TIME = 14


def test_ltcube_threaded(dirs):
    return run_gtltcube(dirs, nthreads=4)
