#!/usr/bin/env python3
"""Download the public GNSS files the validation cases need (Python 3, standard library only).

    python validation/fetch.py --data DIR [--region ak,co,...] [--check] [--archives]

Reads validation/cases.csv (next to this script) and lays the data out as the cases expect:
    DIR/<region>/<day>/<base_file>, <rover_file>, <nav entries>   (2.11 obs plain .YYo; RINEX 3 .crx.gz kept)
    DIR/orbits/<sp3>                                              (CODE final orbit, stored uncompressed)
    DIR/antex/igs20.atx
--check only asks each archive whether a file is there (HEAD, else a 1-byte GET) and downloads nothing.
RINEX 2.11 observations come Hatanaka-compressed; they are expanded with the `hatanaka` Python package if
installed, else the `crx2rnx` program on PATH; with neither, the .YYd file is kept and the run says so.
"""
import argparse, csv, gzip, io, json, os, shutil, subprocess, sys, time, urllib.error, urllib.parse
import urllib.request, zipfile
from datetime import date
from pathlib import Path

UA = {"User-Agent": "geomaticist-gnss-validation-fetch"}
NOAA = "https://noaa-cors-pds.s3.amazonaws.com/rinex"
SOPAC = "https://garner.ucsd.edu/pub/rinex"
BKG = "https://igs.bkg.bund.de/root_ftp"
RBMC = "https://geoftp.ibge.gov.br/informacoes_sobre_posicionamento_geodesico/rbmc"
SATREF = "https://rinex.geodetic.gov.hk/rinex3"
GA_API = "https://data.gnss.ga.gov.au/api/v1/rinexFiles?"
CODE = "https://download.aiub.unibe.ch/CODE"
WHU = "ftp://igs.gnsswhu.cn/pub/gps/data/daily"  # IGS global data centre at Wuhan University (anonymous FTP)
ANTEX_URL = "https://files.igs.org/pub/station/general/igs20.atx"

# Archive templates. {y} year, {yy} 2-digit year, {doy} day of year, {s} 4-char station (lower case),
# {name} the wanted file name. The second field says how the fetched bytes become the stored file.
SOURCES = {
    "noaa-obs2": (NOAA + "/{y}/{doy}/{s}/{s}{doy}0.{yy}d.gz", "gz+crx"),  # NOAA CORS (AWS open data)
    "sopac-obs2": (SOPAC + "/{y}/{doy}/{s}{doy}0.{yy}d.Z", "Z+crx"),  # SOPAC garner
    "igs-obs2": (BKG + "/IGS/obs/{y}/{doy}/{s}{doy}0.{yy}d.Z", "Z+crx"),  # IGS at BKG
    "igs-obs2gz": (BKG + "/IGS/obs/{y}/{doy}/{s}{doy}0.{yy}d.gz", "gz+crx"),
    "rbmc-obs2": (RBMC + "/dados/{y}/{doy}/{s}{doy}1.zip", "zip+crx"),  # IBGE RBMC: zip of .d/.n/.g
    "sopac-obs3": (SOPAC + "/{y}/{doy}/{name}", "keep"),
    "igs-obs3": (BKG + "/IGS/obs/{y}/{doy}/{name}", "keep"),
    "epn-obs3": (BKG + "/EUREF/obs/{y}/{doy}/{name}", "keep"),  # EPN data centre at BKG
    "rbmc-obs3": (RBMC + "/dados_RINEX3/{y}/{doy}/{name}", "keep"),
    "satref-obs3": (SATREF + "/{y}/{doy}/{s}/30s/{name}", "keep"),  # Hong Kong SatRef
    "whu-obs3": (WHU + "/{y}/{doy}/{yy}d/{name}", "keep"),
    "ga-obs3": ("ga-api:3", "keep"),  # Geoscience Australia: the API names the file's storage URL
    "ga-obs2": ("ga-api:2", "gz+crx"),  # GA RINEX 2 daily: {s}{doy}0.{yy}d.gz
    "noaa-nav2": (NOAA + "/{y}/{doy}/{name}.gz", "gz"),
    "igs-nav3": (BKG + "/IGS/BRDC/{y}/{doy}/{name}", "keep"),
    "igs-nav3wrd": (BKG + "/IGS/BRDC/{y}/{doy}/BRDC00WRD_R_{y}{doy}0000_01D_MN.rnx.gz", "keep"),
    "code-sp3": (CODE + "/{y}/{name}.gz", "gz"),
    "igs-antex": (ANTEX_URL, "keep"),
}
NAV = {"nav2": ["noaa-nav2"], "nav3": ["igs-nav3", "igs-nav3wrd"], "sp3": ["code-sp3"], "antex": ["igs-antex"]}
# The archives tried per region and file kind, in order; the first that has the file wins.
ARCHIVES = {
    "ak": {"obs2": ["noaa-obs2"], "obs3": ["igs-obs3"], **NAV},
    "co": {"obs2": ["noaa-obs2"], "obs3": ["igs-obs3"], **NAV},
    "hi": {"obs2": ["noaa-obs2", "sopac-obs2"], "obs3": ["sopac-obs3", "igs-obs3"], **NAV},
    "au": {"obs2": ["igs-obs2", "igs-obs2gz"], "obs3": ["ga-obs3", "igs-obs3"], **NAV},
    "br": {"obs2": ["rbmc-obs2"], "obs3": ["rbmc-obs3", "igs-obs3"], **NAV},
    "eu": {"obs2": ["igs-obs2", "igs-obs2gz"], "obs3": ["epn-obs3", "igs-obs3"], **NAV},
    "hk": {"obs2": ["igs-obs2", "igs-obs2gz"], "obs3": ["satref-obs3", "igs-obs3"], **NAV},
    "sea": {"obs2": ["sopac-obs2", "ga-obs2", "igs-obs2"], "obs3": ["ga-obs3", "igs-obs3", "whu-obs3"], **NAV},
}


def kind_of(name):
    base = name.rsplit("/", 1)[-1]
    if base.startswith("BRDC") and base.endswith("_MN.rnx.gz"):
        return "nav3"
    if base.startswith("brdc"):
        return "nav2"
    if base.upper().endswith(".SP3"):
        return "sp3"
    if base.endswith(".atx"):
        return "antex"
    return "obs3" if base.endswith(".crx.gz") else "obs2"


def targets(cases, regions):
    """(region, kind, day, wanted name, path under DIR), each once."""
    seen = {}
    for r in cases:
        if r["region"] not in regions:
            continue
        reg, day = r["region"], r["day"]
        for name in [r["base_file"], r["rover_file"], *filter(None, r["nav"].split(";"))]:
            seen.setdefault(f"{reg}/{day}/{name}", (reg, kind_of(name), day, name))
        if r["sp3"]:
            seen.setdefault(f"orbits/{r['sp3']}", (reg, "sp3", day, r["sp3"]))
    seen.setdefault("antex/igs20.atx", (sorted(regions)[0], "antex", "", "igs20.atx"))
    return [(*v, k) for k, v in seen.items()]


def request(url, method="GET", headers=None, timeout=60):
    return urllib.request.urlopen(urllib.request.Request(url, method=method, headers={**UA, **(headers or {})}),
                                  timeout=timeout)


def ga_location(name, day, ver):
    """The storage URL Geoscience Australia's API gives for this exact file name (RINEX version ver)."""
    q = urllib.parse.urlencode(dict(stationId=name[:4].upper(), startDate=f"{day}T00:00:00Z",
                                    endDate=f"{day}T23:59:59Z", fileType="obs", rinexVersion=ver, filePeriod="01D"))
    try:
        with request(GA_API + q) as h:
            rows = json.load(h)
    except urllib.error.HTTPError as e:
        if e.code != 404:  # the API answers 404 when it has no file for that station and day
            raise
        rows = []
    for row in rows:
        if urllib.parse.unquote(row["fileLocation"].split("?")[0]).endswith("/" + name):
            return row["fileLocation"]
    raise LookupError(f"GA API lists no {name}")


def urls(kind, region, day, name):
    """(source key, URL, transform) candidates in archive order."""
    base = name.rsplit("/", 1)[-1]
    d = date.fromisoformat(day) if day else date(2024, 1, 1)
    f = dict(y=d.year, yy=f"{d.year % 100:02d}", doy=f"{d.timetuple().tm_yday:03d}", s=base[:4].lower(), name=base)
    for key in ARCHIVES[region][kind]:
        tpl, how = SOURCES[key]
        if tpl.startswith("ga-api"):  # resolved later, by name
            tpl = tpl + ":" + (base if tpl.endswith("3") else f"{f['s']}{f['doy']}0.{f['yy']}d.gz")
        yield key, tpl.format(**f), how


def probe(url):
    """HTTP status of a URL without downloading it: HEAD, else a 1-byte ranged GET (FTP: open, then close)."""
    if url.startswith("ftp://"):
        for n in range(3):  # busy FTP servers refuse logins for a while (421)
            try:
                with urllib.request.urlopen(url, timeout=60):
                    return 200
            except Exception as e:  # noqa: BLE001
                if "421" not in str(e) or n == 2:
                    return f"{type(e).__name__}: {e}"
                time.sleep(20)
    try:
        with request(url, "HEAD") as h:
            return h.status
    except urllib.error.HTTPError as e:
        if e.code not in (400, 403, 405, 501):
            return e.code
    except Exception as e:  # noqa: BLE001 - network errors are reported, not raised
        return type(e).__name__
    try:
        with request(url, headers={"Range": "bytes=0-0"}) as h:
            return h.status
    except urllib.error.HTTPError as e:
        return e.code
    except Exception as e:  # noqa: BLE001
        return type(e).__name__


def unlzw(data):
    """Unix `compress` (.Z) decoder: LZW, 9..maxbits codes, packed in groups of 8 codes."""
    if data[:2] != b"\x1f\x9d":
        raise ValueError("not a .Z file")
    maxbits, block = data[2] & 0x1F, data[2] & 0x80
    bits, mark, count, pos, out, prev = 9, 3, 0, 24, bytearray(), None
    table = [bytes([i]) for i in range(256)] + ([b""] if block else [])
    total = len(data) * 8
    while pos + bits <= total:
        if prev is not None and len(table) > (1 << bits) - 1 and bits < maxbits:
            mark += -(-count // 8) * bits  # skip to the end of this group of 8 codes
            pos, count, bits = mark * 8, 0, bits + 1
            continue
        i = pos >> 3
        code = (int.from_bytes(data[i:i + 3], "little") >> (pos & 7)) & ((1 << bits) - 1)
        pos, count = pos + bits, count + 1
        if block and code == 256:
            mark += -(-count // 8) * bits
            pos, count, bits, prev = mark * 8, 0, 9, None
            del table[257:]
            continue
        if code < len(table):
            entry = table[code]
            if prev is not None:
                table.append(prev + entry[:1])
        elif code == len(table) and prev is not None:
            entry = prev + prev[:1]
            table.append(entry)
        else:
            raise ValueError("corrupt .Z data")
        out += entry
        prev = entry
    return bytes(out)


def uncrx(raw):
    """Hatanaka -> RINEX 2.11 text, or None when no decompressor is installed."""
    try:
        import hatanaka
        return hatanaka.decompress(raw)
    except ImportError:
        pass
    exe = shutil.which("crx2rnx") or shutil.which("CRX2RNX")
    if exe:
        return subprocess.run([exe, "-"], input=raw, capture_output=True, check=True).stdout
    return None


def store(raw, how, dest, notes):
    if how.startswith("gz"):
        raw = gzip.decompress(raw)
    elif how.startswith("Z"):
        raw = unlzw(raw)
    elif how.startswith("zip"):
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            raw = z.read(next(n for n in z.namelist() if n.lower().endswith("d")))
    if how.endswith("crx"):
        obs = uncrx(raw)
        if obs is None:
            dest = dest.with_name(dest.name[:-1] + "d")
            notes.append(f"no Hatanaka decompressor (pip install hatanaka, or crx2rnx on PATH): kept {dest}")
        else:
            raw = obs
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + ".part")
    tmp.write_bytes(raw)
    os.replace(tmp, dest)


def fetch(url, tries=3):
    for n in range(tries):
        try:
            with request(url, timeout=300) as h:
                return h.read()
        except urllib.error.HTTPError as e:
            if e.code == 404 or n == tries - 1:
                raise
        except Exception:  # noqa: BLE001 - retried, then raised
            if n == tries - 1:
                raise
        time.sleep(5 * (n + 1))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", help="data directory")
    ap.add_argument("--region", default=",".join(ARCHIVES), help="comma list of regions")
    ap.add_argument("--check", action="store_true", help="only check that each file is on its archive")
    ap.add_argument("--archives", action="store_true", help="print the archive table and stop")
    a = ap.parse_args()
    if a.archives:
        for reg, kinds in ARCHIVES.items():
            for kind, keys in kinds.items():
                print(f"{reg:4} {kind:6} " + "  then  ".join(SOURCES[k][0] for k in keys))
        return
    if not a.data:
        ap.error("--data is required")
    regions = set(a.region.split(","))
    with open(Path(__file__).with_name("cases.csv"), newline="", encoding="utf-8") as f:
        cases = list(csv.DictReader(f))
    root, errors, notes, tally = Path(a.data), [], [], {}
    for reg, kind, day, name, rel in targets(cases, regions):
        dest = root / rel
        if not a.check and (dest.exists() or dest.with_name(dest.name[:-1] + "d").exists() and kind == "obs2"):
            continue
        ok, tried = False, []
        for key, url, how in urls(kind, reg, day, name):
            try:
                if url.startswith("ga-api:"):
                    _, ver, gname = url.split(":")
                    url = ga_location(gname, day, ver)
                if a.check:
                    status = probe(url)
                    print(f"{status}  {url.split('?')[0]}")
                    ok = status in (200, 206)
                    if not ok:
                        tried.append(f"{key}: {status}")
                else:
                    store(fetch(url), how, dest, notes)
                    print(f"got  {rel}  <- {key}")
                    ok = True
            except Exception as e:  # noqa: BLE001 - next archive, then reported
                tried.append(f"{key}: {e}")
                if a.check:
                    print(f"ERR  {key} {name}: {e}")
            time.sleep(0.2)
            if ok:
                break
        r = tally.setdefault(reg if kind not in ("sp3", "antex") else kind, [0, 0])
        r[0 if ok else 1] += 1
        if not ok:
            errors.append(f"{rel}: " + ("; ".join(tried) or "not on any archive"))
    print("\nregion   resolved  failed" if a.check else "\nregion   ok  failed")
    for reg, (good, bad) in sorted(tally.items()):
        print(f"{reg:8} {good:8} {bad:7}")
    for n in dict.fromkeys(notes):
        print("NOTE", n)
    if errors:
        print(f"\n{len(errors)} file(s) not {'found' if a.check else 'fetched'}:")
        print("\n".join("  " + e for e in errors))
        sys.exit(1)


if __name__ == "__main__":
    main()
