#!/usr/bin/env python
"""Merge FSSC weekly FT2 files into one FT2 file for the ltcube benchmarks.

The weekly files are fixed versions (lat_spacecraft_weekly_wNNN_p310_v001.fits
from https://heasarc.gsfc.nasa.gov/FTP/fermi/data/lat/weekly/spacecraft/),
unlike the mission-long merged file, which is replaced as data arrive. So the
merged file can be rebuilt exactly from the list in its manifest.

Rows are concatenated in time order. A row that starts before the previous
file's last STOP is dropped and counted. All columns are kept, so the file
looks like an ordinary FT2 file to gtltcube.

  merge_ft2.py --out ft2_weekly_w009-w552_p310.fits WEEKLY.fits ...

Writes OUT and OUT with .manifest.json (input names, their SHA-256, row
counts, time ranges, and the merged file's SHA-256).

See doc/proposals/ltcube-pixel-threading.md.
"""

import argparse
import re
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

import ltcube_common as lc

WEEKLY_URL = "https://heasarc.gsfc.nasa.gov/FTP/fermi/data/lat/weekly/spacecraft/"


def week_number(path):
    m = re.search(r"_w(\d+)_", Path(path).name)
    return int(m.group(1)) if m else -1


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("files", nargs="+", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args(argv)

    # The SC_DATA rows are copied byte for byte from the input files, as
    # ftmerge does. Going through astropy's table layer instead changes the
    # data: it drops TUNITn when built from a plain array, and it converts
    # logical (TFORM 'L') columns such as IN_SAA on the way in and out, which
    # turned every 'F' into 'T' or NULL in earlier versions of this script.
    files = sorted(args.files, key=lambda p: (week_number(p), p.name))
    segments = []          # (path, byte offset, byte length)
    inputs = []
    coldef_cards = None
    row_bytes = None
    last_stop = -np.inf
    dropped = 0
    total = 0
    tstart = tstop = None
    first_headers = None
    for path in files:
        with fits.open(path, memmap=False) as hdul:
            names = [h.name for h in hdul]
            if names != ["PRIMARY", "SC_DATA"]:
                print(f"note: {path.name} has HDUs {names}; only SC_DATA is merged",
                      file=sys.stderr)
            table_hdu = hdul["SC_DATA"]
            header = table_hdu.header
            cards = [(k, header[k]) for k in header
                     if re.match(r"(TTYPE|TFORM|TUNIT|TLMIN|TLMAX|TNULL|TSCAL|"
                                 r"TZERO|TDIM)\d+$", k)]
            cards += [(k, header[k]) for k in ("NAXIS1", "TFIELDS")]
            if first_headers is None:
                first_headers = (hdul[0].header.copy(), header.copy())
                coldef_cards = cards
                row_bytes = header["NAXIS1"]
            elif sorted(cards) != sorted(coldef_cards):
                raise SystemExit(f"{path.name}: SC_DATA column definitions differ "
                                 f"from {files[0].name}")
            data_offset = table_hdu.fileinfo()["datLoc"]
            start = np.array(table_hdu.data["START"], dtype=np.float64)
            stop = np.array(table_hdu.data["STOP"], dtype=np.float64)
        nrows = len(start)
        info = {"name": path.name, "sha256": lc.sha256_file(path), "nrows": nrows,
                "tstart": float(start[0]) if nrows else None,
                "tstop": float(stop[-1]) if nrows else None}
        if nrows:
            if np.any(np.diff(start) < 0):
                raise SystemExit(f"{path.name}: START is not sorted")
            # START is sorted, so the rows to keep are a suffix.
            first = int(np.searchsorted(start, last_stop, side="left"))
            info["dropped_overlap"] = first
            dropped += first
            if first < nrows:
                segments.append((path, data_offset + first * row_bytes,
                                 (nrows - first) * row_bytes))
                total += nrows - first
                if tstart is None:
                    tstart = float(start[first])
                tstop = float(stop[-1])
                last_stop = tstop
        inputs.append(info)
        print(f"  {path.name}: {nrows} rows", flush=True)

    primary, table = first_headers
    for header in (primary, table):
        for key in ("CHECKSUM", "DATASUM"):
            header.remove(key, ignore_missing=True)
        if "TSTART" in header:
            header["TSTART"] = tstart
        if "TSTOP" in header:
            header["TSTOP"] = tstop
        if "FILENAME" in header:
            header["FILENAME"] = args.out.name
    with fits.open(files[-1]) as hdul:
        for key in ("DATE-END",):
            if key in hdul[0].header:
                primary[key] = hdul[0].header[key]
                if key in table:
                    table[key] = hdul[0].header[key]
    primary.add_history(f"Merged from {len(files)} FSSC weekly FT2 files "
                        f"{files[0].name} .. {files[-1].name} by merge_ft2.py")

    table["NAXIS2"] = total
    # Placeholders, so adding the real checksums later doesn't resize headers.
    for header in (primary, table):
        header["CHECKSUM"] = ("0" * 16, "HDU checksum")
        header["DATASUM"] = ("0", "data unit checksum")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    block = 2880
    with open(args.out, "wb") as out:
        out.write(primary.tostring(padding=True).encode("ascii"))
        out.write(table.tostring(padding=True).encode("ascii"))
        for path, offset, length in segments:
            with open(path, "rb") as src:
                src.seek(offset)
                remaining = length
                while remaining:
                    chunk = src.read(min(remaining, 1 << 24))
                    if not chunk:
                        raise SystemExit(f"{path.name}: unexpected end of file")
                    out.write(chunk)
                    remaining -= len(chunk)
        nbytes = total * row_bytes
        out.write(b"\0" * ((-nbytes) % block))

    # Fill in CHECKSUM/DATASUM. Only the headers are rewritten; the data are
    # not loaded through the table layer.
    with fits.open(args.out, mode="update") as hdul:
        for hdu in hdul:
            hdu.add_checksum()

    manifest = {
        "file": args.out.name, "sha256": lc.sha256_file(args.out),
        "size_bytes": args.out.stat().st_size,
        "nrows": int(total), "tstart": tstart, "tstop": tstop,
        "dropped_overlap_rows": dropped, "source_url": WEEKLY_URL,
        "inputs": inputs,
    }
    lc.write_json(Path(str(args.out) + ".manifest.json"), manifest)
    print(f"{args.out}: {total} rows, MET {tstart!r} - {tstop!r}, "
          f"{dropped} overlapping rows dropped")
    return 0


if __name__ == "__main__":
    sys.exit(main())
