# Changelog

All notable changes to this project are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/).

## Unreleased

## 0.2.0 - 2026-12-17

- Validation: `docs/VALIDATION.md` with results against NGS published coordinates, a worldwide CORS study
  that anyone can rerun, and a timing comparison with RTKLIB. A CI test solves three NOAA CORS baselines
  (65 m, 27 km, 119 km) and PPP at three stations and checks them against NGS coordinates
  (`data/validation`).
- Fixed: a T04 whose header already held the setup's antenna height could get a wrong one. The decoder
  reduced the point record's measured height by the method byte of the setup record, which is not always
  the method the height was entered with (a height to the bottom of the quick release was reduced as one
  to the lever of the extension, 0.146 m too high). The header's height now stands whenever one
  measure-up method takes the measured height to it.
- Fixed: a gzipped ANTEX file (`--antex file.atx.gz`) was read as empty, so no antenna was corrected; it is
  now unpacked.
- Static baselines: the short-line search. A line up to `short_km` (3 km) whose usual fix does not pass
  is searched for the one position where the phases of every epoch agree in their fractional cycle. It
  uses no code and no arcs, so a rover under trees (a new arc every few epochs, codes metres off) can be
  fixed. The result's fix mode is `short-line search`; `fix.short` records the agreement, the next
  candidate and the validation, also when the search refuses. Options `short_km`, `short_box`,
  `short_q_min`, `short_margin`, `short_share_min`, `short_sats_min`. When systems were left out for want
  of antenna calibrations at both ends (`cal_rule` own) and the search does not pass on the rest, the
  position is found with every system and computed with the calibrated ones alone (`fix.short.seeded`,
  `fix.short.found_with`).
- Static baselines: a receiver whose codes are tens of metres off (under trees) is no longer refused as
  having moved during the session.

## 0.1.0 - 2026-11-16

First public release.

- Engine: static baselines, static and kinematic PPP (optional PPP-AR), kinematic PPK with camera events
  and stop-and-go occupations.
- RINEX 2/3/4 reading (plain, gzip, Hatanaka), trimming, decimation and conversion; event and
  kinematic-marking tools for office software.
- Raw receiver decoders: Trimble T04/T02/T01/T00, Leica MDB, Topcon/Javad GREIS, RTCM 3, u-blox UBX,
  NovAtel, Septentrio SBF.
- The `gnss` command line and the `geomaticist_gnss_py` Python bindings, with commented examples.
- Sample data: one hour from two NOAA CORS stations (GODE, GODN) with the day's broadcast orbits.
