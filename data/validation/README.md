# Validation data: NOAA CORS GODE, LOYF and LOYC with IGS products

Four hours (2025-06-15 12:00:00 to 15:59:30 GPS time, 30 s) from three NOAA CORS stations in Maryland and
Virginia, USA, with the products to process them precisely. The test `cors_validation` and
[docs/VALIDATION.md](../../docs/VALIDATION.md) use them.

| file | what |
|---|---|
| `gode1660.25o.gz` | GODE (Septentrio PolaRx5TR, AOAD/M_T JPLA), NASA Goddard, Greenbelt MD |
| `loyf1660.25o.gz` | LOYF (Leica GR30, LEIAR10), 27 km from GODE |
| `loyc1660.25o.gz` | LOYC (Leica GR30, LEIAR10), 119 km from GODE |
| `IGS0OPSFIN_20251660000_01D_15M_ORB.SP3.gz` | IGS final orbits, whole day |
| `IGS0OPSFIN_20251660000_01D_30S_CLK.CLK.gz` | IGS final clocks, 11:30 to 16:30 |
| `ngs20_20250615.atx.gz` | NGS antenna calibrations: the satellites valid on the day and the three receiver antennas |
| `make_bundle.py` | rebuilds the files above from the downloads |
| `compare_rtklib.py` | solves the same baselines with `gnss` and RTKLIB's `rnx2rtkp`, times both, compares both with NGS |

GODN, the fourth station, is in [data/cors](../cors/README.md) (one hour), with the broadcast navigation
files that these cases also use.

GODE's radome (JPLA) has no calibration of its own; the engine uses the AOAD/M_T's NONE calibration and says
so in a note, which is also the antenna NGS's coordinate record for GODE names.

## Sources

- Observations: NOAA CORS Network, <https://noaa-cors-pds.s3.amazonaws.com/rinex/2025/166/> (station
  folders `gode`, `loyf`, `loyc`); cut with `gnss rinex trim` to code and phase in the four hours.
- Published coordinates (the reference): NGS ITRF2020 coordinate files,
  <https://noaa-cors-pds.s3.amazonaws.com/coord/coord_20/> (`gode_20.coord.txt` and so on).
- Orbits and clocks: IGS final products, GPS week 2371, from the IGS data centre at BKG,
  <https://igs.bkg.bund.de/root_ftp/IGS/products/2371/>.
- Antenna calibrations: `ngs20.atx` from <https://geodesy.noaa.gov/ANTCAL/>.

To rebuild: download those files into one folder and run
`python make_bundle.py FOLDER` with `gnss` on the PATH (or `GNSS=path/to/gnss`).

NOAA CORS data and NGS products are works of the US Government, in the public domain in the United States.
IGS products are freely available for any use, with acknowledgement of the IGS.
