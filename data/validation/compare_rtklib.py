#!/usr/bin/env python3
"""Solve the validation baselines with `gnss baseline` and with RTKLIB's rnx2rtkp on the same files; print
the time each takes and how far each lands from the NGS published vector.

Usage:  python compare_rtklib.py GNSS RNX2RTKP WORK_DIR [DAY_DIR]

GNSS and RNX2RTKP are the two programs. WORK_DIR is an empty folder for the unpacked inputs and the outputs.
DAY_DIR, optional, holds the NOAA daily files gode1660.25o.gz and loyf1660.25o.gz for the 24-hour case.
Both programs read the same plain (unpacked) RINEX, orbits, clocks and antenna file; times are wall-clock
for the whole process (reading, solving, writing), best of three runs.

Settings follow common practice for each program rather than trying to make them identical:
- gnss: defaults (GPS, GLONASS, Galileo; 10 degree mask; it picks the ambiguity strategy for the length).
- rnx2rtkp: static, GPS + GLONASS + Galileo, L1 + L2, 10 degree mask, precise orbits and clocks where given,
  antenna calibrations and heights from the RINEX headers; one hour on a short line: ionosphere from the
  broadcast model and continuous ambiguity resolution (GLONASS off); four hours and longer on long lines:
  the ionosphere-free combination, float, as RTKLIB cannot fix ionosphere-free ambiguities.
"""

import gzip
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
CORS = os.path.join(HERE, "..", "cors")

# NGS published ITRF2020 (epoch 2020.0) positions and velocities of the antenna reference points, and the
# antenna heights (ARP above marker) in the RINEX headers.
ST = {
    "gode": ([1130773.531, -4831253.617, 3994200.495], [-0.0152, 0.0002, 0.0022], 0.0614),
    "godn": ([1130760.752, -4831298.683, 3994155.197], [-0.0152, 0.0002, 0.0022], 0.0083),
    "loyf": ([1157208.645, -4828360.537, 3990104.418], [-0.0153, 0.0010, 0.0021], 0.0),
    "loyc": ([1013231.959, -4850377.248, 4002802.512], [-0.0154, 0.0006, 0.0020], 0.0),
}

SP3 = "IGS0OPSFIN_20251660000_01D_15M_ORB.SP3"
CLK = "IGS0OPSFIN_20251660000_01D_30S_CLK.CLK"
ATX = "ngs20_20250615.atx"


def up(p):
    lon = math.atan2(p[1], p[0])
    lat = math.atan2(p[2], math.hypot(p[0], p[1]) * (1 - 0.00669438))
    return [math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat)]


def enu(at, d):
    lon = math.atan2(at[1], at[0])
    lat = math.atan2(at[2], math.hypot(at[0], at[1]) * (1 - 0.00669438))
    sl, cl, sp, cp = math.sin(lon), math.cos(lon), math.sin(lat), math.cos(lat)
    return [-sl * d[0] + cl * d[1],
            -sp * cl * d[0] - sp * sl * d[1] + cp * d[2],
            cp * cl * d[0] + cp * sl * d[1] + sp * d[2]]


def at(s, dt):
    x, v, _ = ST[s]
    return [a + b * dt for a, b in zip(x, v)]


def unpack(src, dst):
    # one folder per source folder (the one-hour and four-hour GODE files share a name), named from the
    # whole path so that two folders with the same name do not collide
    folder = os.path.dirname(os.path.abspath(src))
    dst = os.path.join(dst, hashlib.sha1(folder.encode()).hexdigest()[:12])
    os.makedirs(dst, exist_ok=True)
    out = os.path.join(dst, os.path.basename(src)[:-3])
    if not os.path.exists(out):
        with gzip.open(src, "rb") as f, open(out, "wb") as g:
            shutil.copyfileobj(f, g)
    return out


def best_of_three(cmd):
    best, out = None, None
    for _ in range(3):
        t = time.perf_counter()
        out = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout
        dt = time.perf_counter() - t
        best = dt if best is None else min(best, dt)
    return best, out


def rtklib_conf(path, base_marker, precise, short):
    lines = [
        "pos1-posmode=static", "pos1-frequency=l1+l2", "pos1-soltype=forward", "pos1-elmask=10",
        "pos1-navsys=13", "pos1-tropopt=saas", "pos1-tidecorr=on",
        f"pos1-ionoopt={'brdc' if short else 'dual-freq'}",
        f"pos1-sateph={'precise' if precise else 'brdc'}",
        f"pos2-armode={'continuous' if short else 'off'}", "pos2-gloarmode=off",
        "out-solformat=xyz", "out-outhead=off",
        "ant1-anttype=*", "ant2-anttype=*", "ant2-postype=xyz",
        f"ant2-pos1={base_marker[0]:.4f}", f"ant2-pos2={base_marker[1]:.4f}",
        f"ant2-pos3={base_marker[2]:.4f}",
    ]
    if precise:
        lines += [f"file-satantfile={precise}", f"file-rcvantfile={precise}"]
    with open(path, "w", newline="\n") as f:
        f.write("\n".join(lines) + "\n")


def case(name, base, rover, files, dt, work, gnss, rtk, precise, short):
    b, r = at(base, dt), at(rover, dt)
    truth = [y - x for x, y in zip(b, r)]
    nav = [unpack(os.path.join(CORS, n), work) for n in ("brdc1660.25n.gz", "brdc1660.25g.gz")]
    prod = [unpack(os.path.join(HERE, n + ".gz"), work) for n in (SP3, CLK, ATX)] if precise else []

    cmd = [gnss, "baseline", files[0], files[1], "--base-xyz", ",".join(f"{v:.4f}" for v in b),
           "--nav", nav[0], "--nav", nav[1], "--json"]
    if precise:
        cmd += ["--sp3", prod[0], "--clk", prod[1], "--antex", prod[2]]
    t_g, out = best_of_three(cmd)
    res = json.loads(out)["result"]
    d_g = enu(b, [x - y for x, y in zip(res["vector"], truth)])

    # RTKLIB works marker to marker: hold the base marker and add the rover's antenna height back
    u = up(b)
    marker = [x - ST[base][2] * k for x, k in zip(b, u)]
    conf = os.path.join(work, f"{name}.conf")
    rtklib_conf(conf, marker, prod[2] if precise else None, short)
    pos = os.path.join(work, f"{name}.pos")
    cmd = [rtk, "-k", conf, "-o", pos, files[1], files[0], *nav, *prod[:2]]
    t_r, _ = best_of_three(cmd)
    last = [l for l in open(pos) if l.strip() and not l.startswith("%")][-1].split()
    q = int(last[5])
    rov = [float(v) + ST[rover][2] * k for v, k in zip(last[2:5], u)]
    d_r = enu(b, [x - y - t for x, y, t in zip(rov, b, truth)])

    km = math.dist([0, 0, 0], truth) / 1000
    for who, t, d, st in (("gnss", t_g, d_g, "fixed" if res["fixed"] else "float"),
                          ("rnx2rtkp", t_r, d_r, {1: "fixed", 2: "float"}.get(q, f"Q={q}"))):
        print(f"| {name} | {km:.3f} | {who} | {st} | {t:.2f} | {math.hypot(d[0], d[1]) * 1e3:.1f} "
              f"| {d[2] * 1e3:+.1f} |")


def main():
    gnss, rtk, work = sys.argv[1:4]
    day = sys.argv[4] if len(sys.argv) > 4 else None
    os.makedirs(work, exist_ok=True)
    dt1 = 5.0 + (165.0 + 12.5 / 24.0) / 365.25
    dt4 = 5.0 + (165.0 + 14.0 / 24.0) / 365.25
    dt24 = 5.0 + (165.0 + 12.0 / 24.0) / 365.25
    v = lambda n: unpack(os.path.join(HERE, n), work)
    print("| case | km | program | result | seconds | horizontal mm | up mm |")
    print("|---|---|---|---|---|---|---|")
    case("GODE-GODN 1 h", "gode", "godn",
         [unpack(os.path.join(CORS, f"{s}1660.25o.gz"), work) for s in ("gode", "godn")],
         dt1, work, gnss, rtk, False, True)
    for r in ("loyf", "loyc"):
        case(f"GODE-{r.upper()} 4 h", "gode", r, [v("gode1660.25o.gz"), v(f"{r}1660.25o.gz")],
             dt4, work, gnss, rtk, True, False)
    if day:
        case("GODE-LOYF 24 h", "gode", "loyf",
             [unpack(os.path.join(day, f"{s}1660.25o.gz"), work) for s in ("gode", "loyf")],
             dt24, work, gnss, rtk, True, False)


if __name__ == "__main__":
    main()
