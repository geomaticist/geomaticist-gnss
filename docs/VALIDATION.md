# Validation

How well the engine's static solutions agree with published station coordinates, how fast it is, and how to
check this yourself. Everything here runs on public data. Section 5 summarises the private testing, in
aggregate only.

| what | data | result |
|---|---|---|
| [CI test](#2-in-every-ci-run) | 3 NOAA CORS baselines (65 m to 119 km), PPP at 3 stations | baselines within 2.7 mm horizontal, 10.7 mm up of NGS |
| [Worldwide CORS study](#3-worldwide-cors-study) | 3,054 baselines, 76 stations, 8 regions, 0.01–89 km, 1–24 h | median 4.8 mm horizontal, 10.5 mm up; 96 % fixed |
| [Speed against RTKLIB](#4-speed-and-rtklib) | the CI baselines and a 24 h one | 2–3 times faster than `rnx2rtkp`, and closer to NGS |
| [Private testing](#5-private-testing) | an earlier implementation, production survey data, receiver logs | 97 parity cases; 229 field vectors; decoders byte-exact |

## 1. Method

- **Reference.** Each station's published ITRF2020 (or IGS20) position of the antenna reference point, moved
  to the middle of the session with its published velocity. The sources are listed for each data set.
- **Solution.** The engine's static baseline (`gnss baseline`, or the same library call) with the base held
  at its published position, or static PPP (`gnss ppp`). Default options unless stated.
- **Error.** Solution minus reference, in east / north / up at the base. *Horizontal* is
  √(dE² + dN²); *up* is dU.
- The published coordinates carry a few millimetres of uncertainty of their own, and some networks publish
  marker positions; there the antenna height from the RINEX header is added.

## 2. In every CI run

`crates/geomaticist-gnss-cli/tests/cors_validation.rs` solves the NOAA CORS files in [data/cors](../data/cors/README.md)
and [data/validation](../data/validation/README.md) (2025-06-15, Maryland and Virginia, USA) and fails if a
result leaves its limit. The reference is the NGS coordinate files (`*_20.coord.txt`, ITRF2020 epoch 2020.0).

| case | orbits | result | dE | dN | dU | limit (horizontal / up) |
|---|---|---|---|---|---|---|
| GODE–GODN, 65 m, 1 h | broadcast | fixed | +0.6 | −0.5 | +0.6 | 5 / 15 |
| GODE–LOYF, 27 km, 4 h | IGS final | fixed | −0.9 | −2.2 | +7.8 | 10 / 25 |
| GODE–LOYC, 119 km, 4 h | IGS final | fixed | −1.3 | +2.3 | +10.7 | 10 / 25 |
| PPP GODE, 4 h, float | IGS final | | +4.1 | −0.8 | −18.7 | 30 / 50 |
| PPP LOYF, 4 h, float | IGS final | | +4.1 | −6.4 | −8.0 | 30 / 50 |
| PPP LOYC, 4 h, float | IGS final | | +10.0 | +4.4 | −22.8 | 30 / 50 |

Millimetres. The 65 m case uses no antenna calibrations; the others use the NGS calibrations
(`ngs20.atx`). PPP's stated one-sigma (realistic) is 8.5 mm horizontal and 16 mm up per component here; its
limits are about three times that.

Run it:

```
cargo test --release -p geomaticist-gnss-cli --test cors_validation -- --nocapture
```

## 3. Worldwide CORS study

3,054 static baselines between public reference stations, solved with the engine and compared with the
networks' published coordinates.

| | |
|---|---|
| stations, lines | 76 stations, 53 lines, 0.01 to 88.7 km |
| sessions | 1, 2 and 4 h windows and 24 h, on 2019-09-23 (solar minimum), 2024-09-23 (solar maximum), 2024-10-10/11 (a severe geomagnetic storm) |
| receivers | several makes (Septentrio, Trimble, NovAtel, Javad and others), as the networks run them |
| systems | GPS, GLONASS, Galileo, BeiDou |
| orbits | CODE final orbits (an IGS analysis centre) for the 2024 days; broadcast otherwise |
| antennas | IGS `igs20.atx` as of GPS week 2438 (October 2026); radomes without a calibration of their own use the antenna's NONE calibration |

| region | network and data archive | reference coordinates |
|---|---|---|
| ak Alaska, co Colorado | NOAA CORS (NOAA open data on AWS) | NGS ITRF2020 coordinate files |
| hi Hawaii | NOAA CORS; SOPAC | NGS (MKEA) and Nevada Geodetic Laboratory daily vectors |
| au Australia | Geoscience Australia (APREF) | APREF solutions (IGS20) |
| br Brazil | IBGE RBMC | SIRGAS weekly solutions |
| eu Europe | IGS / EUREF data centre at BKG | EPN cumulative solution C2415 |
| hk Hong Kong | Hong Kong SatRef | APREF solutions |
| sea Southeast Asia | IGS data centre at BKG | APREF solutions, IGS cumulative solution |

A few stations in Hong Kong and Southeast Asia have only IGS14 solutions; the difference from IGS20 is a
few millimetres.

### Results

Millimetres. *Fixed* is the share of the cases that ran; the error columns cover the solved cases.

| group | cases | solved | fixed | horizontal median | horizontal 90 % | up median | up 90 % |
|---|---|---|---|---|---|---|---|
| Alaska | 255 | 245 | 85 % | 4.7 | 15.2 | 9.0 | 37.7 |
| Colorado | 285 | 285 | 99 % | 6.7 | 14.0 | 8.4 | 28.2 |
| Australia | 319 | 319 | 100 % | 3.7 | 7.1 | 9.3 | 20.8 |
| Brazil | 629 | 616 | 95 % | 5.4 | 13.5 | 15.9 | 41.6 |
| Europe | 224 | 210 | 100 % | 3.7 | 8.4 | 5.8 | 17.0 |
| Hawaii | 240 | 240 | 98 % | 4.3 | 10.8 | 9.0 | 28.7 |
| Hong Kong | 638 | 522 | 99 % | 4.7 | 10.1 | 10.4 | 25.3 |
| Southeast Asia | 464 | 454 | 94 % | 6.1 | 16.1 | 11.3 | 37.3 |
| **all** | **3,054** | **2,891** | **96 %** | **4.8** | **12.1** | **10.5** | **31.0** |

| session | cases | solved | fixed | horizontal median | horizontal 90 % | up median | up 90 % |
|---|---|---|---|---|---|---|---|
| 1 h | 1,668 | 1,569 | 94 % | 5.6 | 14.4 | 12.5 | 37.7 |
| 2 h | 834 | 793 | 98 % | 4.6 | 10.8 | 9.7 | 27.9 |
| 4 h | 417 | 398 | 99 % | 4.0 | 9.0 | 7.8 | 21.1 |
| 24 h | 135 | 131 | 100 % | 3.0 | 5.9 | 4.6 | 15.8 |

The whole study solves in about 5 minutes on a 16-core desktop (12 cases at a time); summed over cases,
reading took 1,896 s and solving 1,625 s.

### What did not solve

163 cases have no result, and the study keeps them in the counts:

- 116 Hong Kong cases on 2024-10-10, two stations: the Hatanaka (CRINEX) reader rejects a record in those
  two files. This is a reader bug, not yet fixed.
- 22 cases: the two stations share too few epochs in the window (data gaps).
- 12 cases at three stations: refused as "the receiver moved during the session". These are fixed stations,
  so the check is too strict there.
- 13 cases: solved but failed the quality checks (Alaska 10, Southeast Asia 2, Brazil 1), all one-hour
  sessions.

The weak spots: one-hour sessions on long lines at solar maximum and in the storm (Alaska's 90th percentile),
and heights in Brazil, near the geomagnetic equator, where the ionosphere is most active.

### Rerun it

The case list, the reference coordinates and a fetch script are in [validation/](../validation):

```
python validation/fetch.py --data DIR     # downloads the RINEX, orbits and igs20.atx into DIR (about 3 GB)
cargo run --release -p geomaticist-gnss-validation -- --data DIR --out results.csv
```

`results.csv` has one row per case (errors, fix status, ratio, times); the summary tables print at the end.
`--region`, `--hours` and `--ids` select cases; `--jobs` sets how many run at a time. One of the 279 files
(`CIMO00ITA_R_20242670000_01D_30S_MO.crx.gz`, Europe, 2024-09-23) is no longer in any public archive we
found: a rerun reports its 44 cases as errors, so the Europe and *all* rows will show 44 fewer solved cases.
A newer `igs20.atx` than the one used here can move individual results by fractions of a millimetre.

## 4. Speed and RTKLIB

[data/validation/compare_rtklib.py](../data/validation/compare_rtklib.py) solves the CI baselines, plus a
24-hour GODE–LOYF session from the NOAA daily files, with `gnss baseline` and with `rnx2rtkp` of
RTKLIB-EX 2.5.1 (the rtklibexplorer release) on the same plain RINEX, orbits, clocks and antenna file. Times
are wall-clock for the whole program (read, solve, write), best of three, on an AMD Ryzen 9 5950X under
Windows 11.

| case | program | result | seconds | horizontal mm | up mm |
|---|---|---|---|---|---|
| GODE–GODN, 65 m, 1 h | gnss | fixed | 0.05 | 0.7 | +0.6 |
| | rnx2rtkp | fixed | 0.16 | 1.4 | +7.6 |
| GODE–LOYF, 27 km, 4 h | gnss | fixed | 0.21 | 2.4 | +7.8 |
| | rnx2rtkp | float | 0.36 | 6.9 | +18.6 |
| GODE–LOYC, 119 km, 4 h | gnss | fixed | 0.17 | 2.7 | +10.7 |
| | rnx2rtkp | float | 0.36 | 45.4 | −30.4 |
| GODE–LOYF, 27 km, 24 h | gnss | fixed | 0.72 | 4.3 | +0.7 |
| | rnx2rtkp | float | 1.72 | 10.0 | +14.5 |

Each program runs with settings usual for it, not identical ones: RTKLIB with L1 + L2 and continuous
ambiguity resolution on the short line, and the ionosphere-free combination (which it solves as a float)
on the long ones; the engine with its defaults, which fix ionosphere-free ambiguities on long lines. The
settings are in the script. RTKLIB is an excellent, widely used program and its other modes may do better on
some of these lines; the point here is that the engine is fast and its long-line results are fixed ones.

```
python data/validation/compare_rtklib.py path/to/gnss path/to/rnx2rtkp WORK_DIR [DAY_DIR]
```

## 5. Private testing

Testing that used data we cannot publish, described in aggregate.

- **Parity with an earlier implementation.** The engine is a port of an earlier implementation in Python,
  checked case by case against it: 97 cases (static baselines, PPP, RINEX and product readers, models,
  receiver decoders) at set tolerances, from bit-exact to 1 µm on final coordinates. All 20 static
  baseline cases agree to 1e-9 m, and every intermediate stage of them (252 files) matches. In the CORS study
  above the two implementations agree to a median of 0.6 mm horizontal and 1.0 mm up on the 2,904 cases both
  ran; the Rust engine has since gained better cycle-slip handling and reads BeiDou from RINEX 3.02 files,
  which raised the fix rate in Australia and Southeast Asia.
- **Production survey jobs.** 92 sessions of 1 to 10 hours on 13 points over 10 days, 229 vectors of
  2 to 21 km, Trimble receivers, read from the receivers' own logs: 222 fixed, 6 float, 1 failed. The
  adjusted network agrees with OPUS-S solutions on the same marks to 0–3.5 mm horizontally and about 2 mm in
  height, and with ties to CORS to 6.6 mm horizontal and 6.9 mm vertical RMS. Antenna heights read from the
  logs agree with those the office software reads on all 92 sessions.
- **Receiver decoders.** Converted to RINEX and compared with the receiver makers' own converters: Trimble
  T01, 28 logs and 25,842 epochs, every RINEX line identical; Topcon, 12,076 of 12,076 epochs with code,
  Doppler and signal strength identical and phase within 0.002 cycle; Septentrio SBF, all values identical.
- **Against commercial office software.** The same jobs were also processed in a commercial office
  package. The engine's results were as precise or better, and it processed all 229 baselines in under
  3 minutes against about 80 minutes, as it solves baselines in parallel. The package is not named and its
  detailed results are not published.

## 6. Limits

- Static solutions only. Kinematic (PPK) results are tested on simulated data in this repository and on
  private flights, and are not part of this document yet.
- One-hour sessions on lines of tens of kilometres during strong ionospheric activity still fail or fix
  wrongly more often than longer sessions; use longer sessions there.
- GLONASS ambiguities stay float between receivers of different makes (inter-channel biases).

Please report results on your own data, good or bad, as an issue.
