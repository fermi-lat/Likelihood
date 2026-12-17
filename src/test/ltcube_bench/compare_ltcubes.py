#!/usr/bin/env python
"""Exact comparison of two livetime cubes (gtltcube output).

Compares, and requires to be identical:
  - COSBINS, RA and DEC in EXPOSURE and WEIGHTED_EXPOSURE (bit for bit);
  - the binning keywords NSIDE, NBRBINS, COSMIN, THETABIN, PHIBINS,
    TSTART, TSTOP, ZENMAX, ZENMIN in those two HDUs;
  - the CTHETABOUNDS table;
  - the GTI extension (unless --data-only).

DATE, CREATOR, FILENAME, CHECKSUM and DATASUM are never compared. Use
--data-only to compare a bench_ltcube cube, which has no GTI extension and
no ZENMAX/ZENMIN keywords (gtltcube's application layer writes those).

When COSBINS differ, reports for each HDU the number of differing bins and
the maximum absolute and relative difference.

Exit status: 0 identical, 1 different, 2 error.

  compare_ltcubes.py A.fits B.fits [--data-only] [--json OUT]
  compare_ltcubes.py --digest A.fits      # per-HDU COSBINS SHA-256 and sum

See doc/proposals/ltcube-pixel-threading.md.
"""

import argparse
import hashlib
import json
import sys

import numpy as np
from astropy.io import fits

CUBE_HDUS = ("EXPOSURE", "WEIGHTED_EXPOSURE")
CUBE_KEYWORDS = ("NSIDE", "NBRBINS", "COSMIN", "THETABIN", "PHIBINS",
                 "TSTART", "TSTOP", "ZENMAX", "ZENMIN")
IGNORED_KEYWORDS = {"DATE", "CREATOR", "FILENAME", "CHECKSUM", "DATASUM"}
# Written by gtltcube's ExposureCube, not by LikeExposure::writeFile, so
# bench_ltcube cubes don't have them.
APP_ONLY_KEYWORDS = ("ZENMAX", "ZENMIN")
CHUNK_ROWS = 4096


def _column(hdu, name):
    """Column as a 2-D native-endian array (rows x bins)."""
    arr = np.asarray(hdu.data[name])
    if arr.ndim == 1:
        arr = arr.reshape(-1, 1)
    return arr.astype(arr.dtype.newbyteorder("="), copy=False)


def cosbins_digest(path):
    """Per-HDU SHA-256 of COSBINS (big-endian float32, row order) and sums.

    The hash is of the values as stored in the file, so it is the same on
    every platform for identical contents.
    """
    result = {}
    with fits.open(path, memmap=True) as hdul:
        for name in CUBE_HDUS:
            cos = np.asarray(hdul[name].data["COSBINS"])
            if cos.ndim == 1:
                cos = cos.reshape(-1, 1)
            h = hashlib.sha256()
            total = 0.0
            for i in range(0, cos.shape[0], CHUNK_ROWS):
                block = cos[i:i + CHUNK_ROWS]
                h.update(np.ascontiguousarray(block, dtype=">f4").tobytes())
                total += float(np.sum(block, dtype=np.float64))
            result[name] = {"sha256": h.hexdigest(), "sum": total,
                            "shape": list(cos.shape)}
    return result


def _compare_float_arrays(a, b):
    """Bitwise comparison in chunks. Returns a stats dict."""
    stats = {"shape_a": list(a.shape), "shape_b": list(b.shape),
             "n_bins": int(a.size), "n_diff": 0, "max_abs": 0.0, "max_rel": 0.0,
             "first_diff_row": None}
    if a.shape != b.shape:
        stats["n_diff"] = None
        return stats
    itype = {4: np.uint32, 8: np.uint64}[a.dtype.itemsize]
    for i in range(0, a.shape[0], CHUNK_ROWS):
        ca = a[i:i + CHUNK_ROWS]
        cb = b[i:i + CHUNK_ROWS]
        neq = ca.view(itype) != cb.view(itype)
        n = int(np.count_nonzero(neq))
        if n == 0:
            continue
        if stats["first_diff_row"] is None:
            stats["first_diff_row"] = int(i + np.argmax(neq.any(axis=1)))
        stats["n_diff"] += n
        da = ca[neq].astype(np.float64)
        db = cb[neq].astype(np.float64)
        absdiff = np.abs(da - db)
        denom = np.maximum(np.abs(da), np.abs(db))
        with np.errstate(divide="ignore", invalid="ignore"):
            rel = np.where(denom > 0, absdiff / denom, 0.0)
        stats["max_abs"] = max(stats["max_abs"], float(np.nanmax(absdiff)))
        stats["max_rel"] = max(stats["max_rel"], float(np.nanmax(rel)))
    return stats


def _compare_keywords(ha, hb, keys):
    diffs = {}
    for key in keys:
        va = ha.get(key)
        vb = hb.get(key)
        if va != vb:
            diffs[key] = [va, vb]
    return diffs


def _other_keyword_diffs(ha, hb, skip):
    """Differences in keywords outside the compared set (informational)."""
    skip = set(skip) | IGNORED_KEYWORDS | {"COMMENT", "HISTORY", ""}
    keys = (set(ha.keys()) | set(hb.keys())) - skip
    return {k: [ha.get(k), hb.get(k)] for k in sorted(keys)
            if ha.get(k) != hb.get(k)}


def _compare_table(hdu_a, hdu_b):
    """Exact comparison of all columns of a small table."""
    diffs = {}
    cols_a = [c.name for c in hdu_a.columns]
    cols_b = [c.name for c in hdu_b.columns]
    if cols_a != cols_b:
        diffs["columns"] = [cols_a, cols_b]
        return diffs
    if len(hdu_a.data) != len(hdu_b.data):
        diffs["nrows"] = [len(hdu_a.data), len(hdu_b.data)]
        return diffs
    for name in cols_a:
        a = np.asarray(hdu_a.data[name])
        b = np.asarray(hdu_b.data[name])
        if not np.array_equal(a, b):
            diffs[name] = {"n_diff": int(np.count_nonzero(a != b)),
                           "max_abs": float(np.max(np.abs(a.astype(float) -
                                                          b.astype(float))))}
    return diffs


def compare(path_a, path_b, data_only=False):
    report = {"a": str(path_a), "b": str(path_b), "identical": True,
              "hdus": {}, "notes": {}}
    with fits.open(path_a, memmap=True) as fa, fits.open(path_b, memmap=True) as fb:
        for name in CUBE_HDUS:
            ha, hb = fa[name], fb[name]
            entry = {}
            keys = CUBE_KEYWORDS if not data_only else tuple(
                k for k in CUBE_KEYWORDS if k not in APP_ONLY_KEYWORDS)
            entry["keywords"] = _compare_keywords(ha.header, hb.header, keys)
            entry["COSBINS"] = _compare_float_arrays(_column(ha, "COSBINS"),
                                                     _column(hb, "COSBINS"))
            for col in ("RA", "DEC"):
                s = _compare_float_arrays(_column(ha, col), _column(hb, col))
                entry[col] = {"n_diff": s["n_diff"], "max_abs": s["max_abs"]}
            ok = (not entry["keywords"]
                  and all(entry[c]["n_diff"] == 0
                          for c in ("COSBINS", "RA", "DEC")))
            entry["identical"] = ok
            report["hdus"][name] = entry
            report["identical"] &= ok
            if not data_only:
                other = _other_keyword_diffs(ha.header, hb.header, CUBE_KEYWORDS)
                if other:
                    report["notes"][name + " other keywords"] = other

        diffs = _compare_table(fa["CTHETABOUNDS"], fb["CTHETABOUNDS"])
        report["hdus"]["CTHETABOUNDS"] = {"identical": not diffs, "diffs": diffs}
        report["identical"] &= not diffs

        if not data_only:
            names_a = {h.name for h in fa}
            names_b = {h.name for h in fb}
            if "GTI" in names_a and "GTI" in names_b:
                diffs = _compare_table(fa["GTI"], fb["GTI"])
            else:
                diffs = {"present": ["GTI" in names_a, "GTI" in names_b]}
            report["hdus"]["GTI"] = {"identical": not diffs, "diffs": diffs}
            report["identical"] &= not diffs
    return report


def print_report(report, out=sys.stdout):
    verdict = "IDENTICAL" if report["identical"] else "DIFFERENT"
    print(f"{verdict}: {report['a']}  vs  {report['b']}", file=out)
    for name, entry in report["hdus"].items():
        status = "ok" if entry["identical"] else "DIFFERS"
        print(f"  {name:18s} {status}", file=out)
        if entry["identical"]:
            continue
        if name in CUBE_HDUS:
            for key, (va, vb) in entry["keywords"].items():
                print(f"    keyword {key}: {va!r} != {vb!r}", file=out)
            s = entry["COSBINS"]
            if s["n_diff"] is None:
                print(f"    COSBINS shape {s['shape_a']} != {s['shape_b']}",
                      file=out)
            elif s["n_diff"]:
                frac = s["n_diff"] / s["n_bins"]
                print(f"    COSBINS: {s['n_diff']} of {s['n_bins']} bins differ "
                      f"({frac:.3g}); max abs {s['max_abs']:.6g}, "
                      f"max rel {s['max_rel']:.6g}; first pixel "
                      f"{s['first_diff_row']}", file=out)
            for col in ("RA", "DEC"):
                if entry[col]["n_diff"]:
                    print(f"    {col}: {entry[col]['n_diff']} differ, max abs "
                          f"{entry[col]['max_abs']:.6g}", file=out)
        else:
            print(f"    {entry['diffs']}", file=out)
    for label, diffs in report["notes"].items():
        print(f"  note, {label} (not compared):", file=out)
        for key, (va, vb) in diffs.items():
            print(f"    {key}: {va!r} vs {vb!r}", file=out)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("files", nargs="+", metavar="FILE")
    parser.add_argument("--data-only", action="store_true",
                        help="skip the GTI extension and the informational "
                             "header notes (for bench_ltcube output)")
    parser.add_argument("--digest", action="store_true",
                        help="print per-HDU COSBINS SHA-256 and sum of each "
                             "FILE instead of comparing")
    parser.add_argument("--json", metavar="OUT",
                        help="also write the full report as JSON ('-' for stdout)")
    args = parser.parse_args(argv)

    try:
        if args.digest:
            digests = {f: cosbins_digest(f) for f in args.files}
            for f, d in digests.items():
                print(f)
                for name, v in d.items():
                    print(f"  {name:18s} sha256:{v['sha256']}  sum {v['sum']:.17g}")
            if args.json:
                text = json.dumps(digests, indent=2)
                if args.json == "-":
                    print(text)
                else:
                    open(args.json, "w").write(text + "\n")
            return 0

        if len(args.files) != 2:
            parser.error("give exactly two files to compare")
        report = compare(args.files[0], args.files[1], args.data_only)
    except (OSError, KeyError, ValueError) as exc:
        print(f"compare_ltcubes: error: {exc}", file=sys.stderr)
        return 2

    print_report(report)
    if args.json:
        text = json.dumps(report, indent=2, default=str)
        if args.json == "-":
            print(text)
        else:
            open(args.json, "w").write(text + "\n")
    return 0 if report["identical"] else 1


if __name__ == "__main__":
    sys.exit(main())
