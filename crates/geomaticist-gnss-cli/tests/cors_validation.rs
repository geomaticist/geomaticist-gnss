//! Validation on real data against published coordinates; see `docs/VALIDATION.md`.
//!
//! The NOAA CORS files in `data/cors` (GODE and GODN, one hour) and `data/validation` (GODE, LOYF and LOYC,
//! four hours, with IGS final orbits and clocks and the NGS antenna calibrations) are solved with the
//! `gnss` command's code and compared with the coordinates the US National Geodetic Survey publishes for the
//! stations: ITRF2020 at epoch 2020.0 with velocities, of the antenna reference points, moved to the middle
//! of the session.

#![allow(clippy::unwrap_used, clippy::many_single_char_names)]

use clap::Parser;
use geomaticist_gnss_cli::{Cli, run};

/// An NGS published ITRF2020 position (epoch 2020.0) and velocity of a station's antenna reference point.
struct Station {
    xyz: [f64; 3],
    vel: [f64; 3],
}

const GODE: Station = Station {
    xyz: [1_130_773.531, -4_831_253.617, 3_994_200.495],
    vel: [-0.0152, 0.0002, 0.0022],
};
const GODN: Station = Station {
    xyz: [1_130_760.752, -4_831_298.683, 3_994_155.197],
    vel: [-0.0152, 0.0002, 0.0022],
};
const LOYF: Station = Station {
    xyz: [1_157_208.645, -4_828_360.537, 3_990_104.418],
    vel: [-0.0153, 0.0010, 0.0021],
};
const LOYC: Station = Station {
    xyz: [1_013_231.959, -4_850_377.248, 4_002_802.512],
    vel: [-0.0154, 0.0006, 0.0020],
};

/// 2025-06-15 (day 166) 12:00 and 14:00 GPS time, the middle of the one-hour and four-hour sessions, in
/// years since 2020.0.
const DT_1H: f64 = 5.0 + (165.0 + 12.5 / 24.0) / 365.25;
const DT_4H: f64 = 5.0 + (165.0 + 14.0 / 24.0) / 365.25;

impl Station {
    fn at(&self, dt: f64) -> [f64; 3] {
        [0, 1, 2].map(|i| self.xyz[i] + self.vel[i] * dt)
    }
}

fn file(dir: &str, name: &str) -> String {
    format!("{}/../../data/{dir}/{name}", env!("CARGO_MANIFEST_DIR"))
}

/// The difference `d` (ECEF) in east / north / up at the latitude and longitude of `at`.
fn to_enu(at: [f64; 3], d: [f64; 3]) -> [f64; 3] {
    // geodetic latitude on GRS80 by iteration; plenty for a rotation
    let (a, f) = (6_378_137.0_f64, 1.0 / 298.257_222_101);
    let e2 = f * (2.0 - f);
    let p = at[0].hypot(at[1]);
    let lon = at[1].atan2(at[0]);
    let mut lat = at[2].atan2(p * (1.0 - e2));
    for _ in 0..5 {
        let n = a / (1.0 - e2 * lat.sin().powi(2)).sqrt();
        let h = p / lat.cos() - n;
        lat = at[2].atan2(p * (1.0 - e2 * n / (n + h)));
    }
    let (sl, cl, sp, cp) = (lon.sin(), lon.cos(), lat.sin(), lat.cos());
    [
        -sl * d[0] + cl * d[1],
        -sp * cl * d[0] - sp * sl * d[1] + cp * d[2],
        cp * cl * d[0] + cp * sl * d[1] + sp * d[2],
    ]
}

fn gnss(args: &[String]) -> serde_json::Value {
    let mut all = vec!["gnss".to_owned()];
    all.extend_from_slice(args);
    all.push("--json".into());
    let cli = Cli::try_parse_from(all).unwrap();
    serde_json::from_str(&run(&cli).unwrap()).unwrap()
}

fn xyz(v: &serde_json::Value) -> [f64; 3] {
    [0, 1, 2].map(|i| v[i].as_f64().unwrap())
}

fn csv(p: [f64; 3]) -> String {
    format!("{},{},{}", p[0], p[1], p[2])
}

/// The products of `data/validation`: IGS final orbits and clocks, NGS antenna calibrations, broadcast
/// navigation (GLONASS frequency numbers).
fn products() -> Vec<String> {
    let v = |n: &str| file("validation", n);
    vec![
        "--sp3".into(),
        v("IGS0OPSFIN_20251660000_01D_15M_ORB.SP3.gz"),
        "--clk".into(),
        v("IGS0OPSFIN_20251660000_01D_30S_CLK.CLK.gz"),
        "--antex".into(),
        v("ngs20_20250615.atx.gz"),
        "--nav".into(),
        file("cors", "brdc1660.25g.gz"),
    ]
}

/// Solves `base -> rover`, checks that it fixed, and returns the difference from the published vector in
/// east / north / up.
fn baseline(
    base: (&str, &Station),
    rover: (&str, &Station),
    dt: f64,
    extra: &[String],
) -> [f64; 3] {
    let mut args = vec![
        "baseline".to_owned(),
        base.0.to_owned(),
        rover.0.to_owned(),
        "--base-xyz".into(),
        csv(base.1.at(dt)),
        "--nav".into(),
        file("cors", "brdc1660.25n.gz"),
    ];
    args.extend_from_slice(extra);
    let v = gnss(&args);
    let r = &v["result"];
    assert_eq!(r["fixed"], true, "the ambiguities must fix: {}", r["notes"]);
    let got = xyz(&r["vector"]);
    let (b, o) = (base.1.at(dt), rover.1.at(dt));
    let d = [0, 1, 2].map(|i| got[i] - (o[i] - b[i]));
    to_enu(b, d)
}

fn check(name: &str, enu: [f64; 3], tol_h: f64, tol_u: f64) {
    let h = enu[0].hypot(enu[1]);
    println!(
        "{name}: dE {:+.1} mm, dN {:+.1} mm, dU {:+.1} mm, horizontal {:.1} mm",
        enu[0] * 1e3,
        enu[1] * 1e3,
        enu[2] * 1e3,
        h * 1e3
    );
    assert!(h < tol_h, "{name}: horizontal off by {h} m");
    assert!(enu[2].abs() < tol_u, "{name}: up off by {} m", enu[2]);
}

/// 65 m, one hour, broadcast orbits, no antenna calibrations (the published values are given to the
/// millimetre, and over 65 m the two antennas' offsets nearly cancel).
#[test]
fn gode_godn_matches_ngs() {
    let enu = baseline(
        (&file("cors", "gode1660.25o.gz"), &GODE),
        (&file("cors", "godn1660.25o.gz"), &GODN),
        DT_1H,
        &["--nav".into(), file("cors", "brdc1660.25g.gz")],
    );
    check("GODE-GODN 65 m 1 h", enu, 0.005, 0.015);
}

/// 27 km and 119 km, four hours, precise orbits and clocks, antenna calibrations.
#[test]
fn gode_loyf_and_loyc_match_ngs() {
    let gode = (file("validation", "gode1660.25o.gz"), &GODE);
    for (name, rover, st) in [
        ("GODE-LOYF 27 km 4 h", "loyf1660.25o.gz", &LOYF),
        ("GODE-LOYC 119 km 4 h", "loyc1660.25o.gz", &LOYC),
    ] {
        let enu = baseline(
            (&gode.0, gode.1),
            (&file("validation", rover), st),
            DT_4H,
            &products(),
        );
        check(name, enu, 0.010, 0.025);
    }
}

/// Static PPP, float, four hours: the stated (realistic) one-sigma is about 8.5 mm horizontal and 16 mm up
/// per component; the limits are about three times that.
#[test]
fn ppp_matches_ngs() {
    for (name, obs, st) in [
        ("PPP GODE 4 h", "gode1660.25o.gz", &GODE),
        ("PPP LOYF 4 h", "loyf1660.25o.gz", &LOYF),
        ("PPP LOYC 4 h", "loyc1660.25o.gz", &LOYC),
    ] {
        let mut args = vec!["ppp".to_owned(), file("validation", obs)];
        args.extend(products());
        let v = gnss(&args);
        let got = xyz(&v["result"]["xyz"]);
        let truth = st.at(DT_4H);
        let enu = to_enu(truth, [0, 1, 2].map(|i| got[i] - truth[i]));
        check(name, enu, 0.030, 0.050);
    }
}
