#!/usr/bin/env python3
"""Rebuild the files in data/validation from the public downloads.

Usage:  python make_bundle.py SRC_DIR [OUT_DIR]

SRC_DIR holds the files as downloaded (see README.md in this folder):
  gode1660.25o.gz, loyf1660.25o.gz, loyc1660.25o.gz        NOAA CORS daily RINEX
  IGS0OPSFIN_20251660000_01D_15M_ORB.SP3.gz                 IGS final orbits
  IGS0OPSFIN_20251660000_01D_30S_CLK.CLK.gz                 IGS final clocks
  ngs20.atx                                                 NGS antenna calibrations

The observation files are cut to 12:00-16:00 GPS time with `gnss rinex trim` (code and phase kept), the
clock file to the same window with 30 minutes either side, and the ANTEX file to the receiver antennas of
these stations and the satellites valid on the day. `gnss` must be on PATH (or set GNSS=path/to/gnss).
"""

import gzip
import os
import shutil
import subprocess
import sys

STATIONS = ("gode", "loyf", "loyc")
START, END = "2025-06-15 12:00:00", "2025-06-15 15:59:30"
CLK_FROM, CLK_TO = (2025, 6, 15, 11, 30), (2025, 6, 15, 16, 30)
DAY = (2025, 6, 15)
ANTENNAS = ("AOAD/M_T        NONE", "LEIAR10         NONE", "TPSCR.G3        SCIS")


def gz_write(path, text):
    with gzip.open(path, "wt", encoding="ascii", newline="\n") as f:
        f.write(text)


def trim_obs(src, out, gnss):
    for s in STATIONS:
        plain = os.path.join(out, f"{s}1660.25o")
        subprocess.run(
            [gnss, "rinex", "trim", os.path.join(src, f"{s}1660.25o.gz"), "-o", plain,
             "--start", START, "--end", END, "--kinds", "CL", "--eol", "lf"],
            check=True,
        )
        with open(plain, "rb") as f, gzip.GzipFile(plain + ".gz", "wb", mtime=0) as g:
            shutil.copyfileobj(f, g)
        os.remove(plain)


def trim_clk(src, out):
    name = "IGS0OPSFIN_20251660000_01D_30S_CLK.CLK"
    with gzip.open(os.path.join(src, name + ".gz"), "rt", encoding="ascii") as f:
        lines = f.read().splitlines()
    end = next(i for i, l in enumerate(lines) if l[60:73] == "END OF HEADER")
    keep = lines[: end + 1]
    for l in lines[end + 1 :]:
        t = tuple(int(x) for x in l[8:34].split()[:5])
        if CLK_FROM <= t <= CLK_TO:
            keep.append(l)
    gz_write(os.path.join(out, name + ".gz"), "\n".join(keep) + "\n")


def valid_on_day(block):
    """A satellite block's VALID FROM / VALID UNTIL include the day."""
    frm = until = None
    for l in block:
        if l[60:].startswith("VALID FROM"):
            frm = tuple(int(float(x)) for x in l[:43].split()[:3])
        elif l[60:].startswith("VALID UNTIL"):
            until = tuple(int(float(x)) for x in l[:43].split()[:3])
    return (frm is None or frm <= DAY) and (until is None or DAY <= until)


def trim_antex(src, out):
    with open(os.path.join(src, "ngs20.atx"), encoding="ascii", errors="replace") as f:
        lines = f.read().splitlines()
    end = next(i for i, l in enumerate(lines) if l[60:73] == "END OF HEADER")
    keep, block = lines[: end + 1], []
    for l in lines[end + 1 :]:
        block.append(l)
        if l[60:].startswith("END OF ANTENNA"):
            head = next(b for b in block if b[60:].startswith("TYPE / SERIAL NO"))
            satellite = head[20:21] in "GRECJ" and head[20:23].strip()[1:].isdigit()
            if (satellite and valid_on_day(block)) or head[:20] in ANTENNAS:
                keep.extend(block)
            block = []
    gz_write(os.path.join(out, "ngs20_20250615.atx.gz"), "\n".join(keep) + "\n")


def main():
    src = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.dirname(os.path.abspath(__file__))
    gnss = os.environ.get("GNSS", "gnss")
    trim_obs(src, out, gnss)
    trim_clk(src, out)
    shutil.copy(os.path.join(src, "IGS0OPSFIN_20251660000_01D_15M_ORB.SP3.gz"), out)
    trim_antex(src, out)


if __name__ == "__main__":
    main()
