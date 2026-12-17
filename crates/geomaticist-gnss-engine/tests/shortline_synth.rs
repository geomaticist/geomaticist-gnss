//! The short-line search end to end on simulated data: a static rover a few hundred metres from its base,
//! under trees (a cycle slip on most satellites every minute or so, codes metres off for a minute at a
//! time). The usual fix has nothing to stand on there; the search finds the integers from the phases alone.
//! The truth is known exactly, so the tests state errors in millimetres.

#![allow(
    clippy::unwrap_used,
    clippy::many_single_char_names,
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::cast_sign_loss,
    clippy::field_reassign_with_default,
    clippy::too_many_lines
)]

use std::collections::BTreeMap;

use geomaticist_gnss_core::{GnssSystem, Sat, StationObs};
use geomaticist_gnss_engine::models::{ecef_to_llh, enu_matrix};
use geomaticist_gnss_engine::ppk::synth::{
    Noise, SynthOrbit, SynthReceiver, SynthSlip, enu_point, simulate,
};
use geomaticist_gnss_engine::tropo::TropoInputs;
use geomaticist_gnss_engine::{Options, StaticResult, solve};
use geomaticist_gnss_products::Antex;

const T0: f64 = 2300.0 * 604_800.0 + 345_600.0;
const BASE: [f64; 3] = [4_395_470.63, 617_743.11, 4_565_607.21];
/// The rover from the base: east, north, up (m).
const ROVER_ENU: [f64; 3] = [-186.2, -338.6, 35.5];

fn receiver(name: &str, seed: u64) -> SynthReceiver {
    let mut r = SynthReceiver::new(name, seed);
    r.signals.insert('G', vec!["L1C".into(), "L2W".into()]);
    r.signals.insert('E', vec!["L1C".into(), "L5Q".into()]);
    r.signals.insert('C', vec!["L2I".into(), "L6I".into()]);
    r.cutoff = 10.0;
    r.doppler = false;
    r
}

struct Scene {
    orbit: SynthOrbit,
    base: StationObs,
    rover: StationObs,
    truth: [f64; 3],
}

/// `minutes` of 5 s data. `trees`: the rover's sky as under a canopy, its codes off by `trees` metres
/// (1 σ) for a minute at a time; 0 for a rover in the open.
fn scene(minutes: f64, systems: &[GnssSystem], trees: f64, seed: u64) -> Scene {
    let code_off = trees;
    let trees = trees > 0.0;
    let orbit = SynthOrbit::constellation(systems, 6, 4, T0);
    let epochs: Vec<f64> = (0..=(minutes * 12.0) as usize)
        .map(|k| T0 + 5.0 * k as f64)
        .collect();
    let truth = enu_point(BASE, ROVER_ENU);
    let mut b = receiver("BASE", 11);
    b.clock = 3.0e-7;
    b.clock_drift = 2.0e-9;
    let base = simulate(&orbit, &b, &|_| BASE, &epochs);
    let mut r = receiver("TREE", seed);
    r.clock = -2.0e-7;
    let mut rng = Noise::new(seed ^ 0x51ED);
    if trees {
        r.phase_noise = 0.006;
        r.code_noise = 1.0;
        // every satellite but a few in the open loses lock again and again, on both bands at once
        for (k, s) in orbit.sats.iter().enumerate() {
            if k % 5 == 0 {
                continue;
            }
            let mut t = T0 + 60.0 * rng.uniform();
            while t < T0 + 60.0 * minutes {
                let tag = T0 + 5.0 * ((t - T0) / 5.0).round();
                for band in [1u8, 2, 5, 6] {
                    r.slips.push(SynthSlip {
                        sat: s.sat,
                        band,
                        t: tag,
                        cycles: (40.0 * (rng.uniform() - 0.5)).round(),
                        flagged: true,
                    });
                }
                t += 20.0 + 80.0 * rng.uniform();
            }
        }
    }
    let mut rover = simulate(&orbit, &r, &|_| truth, &epochs);
    // the search starts from the float solution, not from the truth
    rover.approx = enu_point(truth, [1.5, -1.0, 2.0]);
    if trees {
        // codes off by metres for a minute at a time (reflections), the same on both bands
        for (k, s) in orbit.sats.iter().enumerate() {
            if k % 5 == 0 {
                continue;
            }
            let Some(sigs) = rover.sats.get_mut(&s.sat) else {
                continue;
            };
            let n = epochs.len();
            let mut bias = vec![0.0; n];
            let mut cur = 0.0;
            for (i, v) in bias.iter_mut().enumerate() {
                if i % 12 == 0 {
                    cur = code_off * rng.normal();
                }
                *v = cur;
            }
            for (code, sig) in sigs.iter_mut() {
                if code.as_str().starts_with('C') {
                    for (v, b) in sig.values.iter_mut().zip(&bias) {
                        *v += b;
                    }
                }
            }
        }
    }
    Scene {
        orbit,
        base,
        rover,
        truth,
    }
}

fn run(sc: &Scene, opts: &Options) -> StaticResult {
    let orb = sc.orbit.orbits();
    let fcn: BTreeMap<Sat, i32> = BTreeMap::new();
    let tin = TropoInputs::default();
    solve(
        &sc.base, &sc.rover, &orb, BASE, opts, None, &fcn, None, &tin,
    )
    .unwrap()
    .0
}

/// Error of the result against the truth: (horizontal, up) in mm.
fn error_mm(sc: &Scene, r: &StaticResult) -> (f64, f64) {
    let (lat, lon, _) = ecef_to_llh(BASE);
    let re = enu_matrix(lat, lon);
    let d = [
        r.rover_xyz[0] - sc.truth[0],
        r.rover_xyz[1] - sc.truth[1],
        r.rover_xyz[2] - sc.truth[2],
    ];
    let enu: Vec<f64> = (0..3)
        .map(|i| re[i][0] * d[0] + re[i][1] * d[1] + re[i][2] * d[2])
        .collect();
    (1000.0 * enu[0].hypot(enu[1]), 1000.0 * enu[2].abs())
}

const ALL: [GnssSystem; 3] = [GnssSystem::Gps, GnssSystem::Galileo, GnssSystem::BeiDou];

#[test]
fn under_trees_the_usual_fix_fails_and_the_search_fixes() {
    let sc = scene(26.0, &ALL, 6.0, 7);
    let mut off = Options::default();
    off.short_km = 0.0;
    let usual = run(&sc, &off);
    assert!(
        !usual.fixed,
        "the scene is meant to defeat the usual fix: {:?}",
        usual.fix
    );
    let r = run(&sc, &Options::default());
    assert!(r.fixed && !r.failed, "{:?}", r.fix);
    assert_eq!(r.fix["mode"], "short-line search");
    let (h, u) = error_mm(&sc, &r);
    assert!(h < 5.0 && u < 10.0, "off by {h:.1} mm, {u:.1} mm up");
    // its σ covers its error
    assert!(r.cov[0][0].sqrt() < 0.03);
    assert!(r.notes.iter().any(|n| n.contains("short-line search")));
}

#[test]
fn with_one_system_and_the_float_metres_off_it_still_fixes() {
    // eight satellites: the float solution ends metres from the truth, outside the search around it;
    // the codes' mean is closer, and the search around that finds the position
    let sc = scene(26.0, &[GnssSystem::Gps], 3.0, 3);
    let r = run(&sc, &Options::default());
    assert!(r.fixed, "{:?}", r.fix);
    let from_float = r.fix["short"]["from_float_m"].as_array().unwrap();
    assert!(
        from_float
            .iter()
            .any(|v| v.as_f64().unwrap().abs() > Options::default().short_box),
        "{from_float:?}"
    );
    assert!(r.fix["short"].get("code_from_float_m").is_some());
    let (h, u) = error_mm(&sc, &r);
    assert!(h < 8.0 && u < 15.0, "off by {h:.1} mm, {u:.1} mm up");
}

/// An ANTEX file with two receiver antennas, each calibrated on the GPS frequencies only.
fn antex_gps_only() -> Antex {
    fn line(body: &str, label: &str) -> String {
        format!("{body:<60}{label}\n")
    }
    let mut t = String::new();
    t += &line("     1.4            M", "ANTEX VERSION / SYST");
    t += &line("A", "PCV TYPE / REFANT");
    t += &line("", "END OF HEADER");
    for name in ["SYNTHA", "SYNTHB"] {
        t += &line("", "START OF ANTENNA");
        t += &line(&format!("{name:<16}NONE"), "TYPE / SERIAL NO");
        t += &line(
            "ROBOT               TEST                     1    01-JAN-20",
            "METH / BY / # / DATE",
        );
        t += &line("     0.0", "DAZI");
        t += &line("     0.0  90.0   5.0", "ZEN1 / ZEN2 / DZEN");
        t += &line("     2", "# OF FREQUENCIES");
        for f in ["G01", "G02"] {
            t += &line(&format!("   {f}"), "START OF FREQUENCY");
            t += &line("      0.00      0.00    100.00", "NORTH / EAST / UP");
            t += &line(&format!("   NOAZI{}", "    0.00".repeat(19)), "");
            t += &line(&format!("   {f}"), "END OF FREQUENCY");
        }
        t += &line("", "END OF ANTENNA");
    }
    Antex::from_bytes(t.into_bytes())
}

#[test]
fn systems_without_a_calibration_find_the_position_but_are_not_in_it() {
    // two antenna types calibrated for GPS only: Galileo and BeiDou are left out, and the eight GPS
    // satellites are too few for the search as set here. The position is found with every system and
    // computed with GPS alone
    let mut sc = scene(26.0, &ALL, 6.0, 7);
    sc.base.antenna = "SYNTHA          NONE".into();
    sc.rover.antenna = "SYNTHB          NONE".into();
    let mut o = Options::default();
    o.short_sats_min = 12;
    let mut atx = antex_gps_only();
    let orb = sc.orbit.orbits();
    let fcn: BTreeMap<Sat, i32> = BTreeMap::new();
    let tin = TropoInputs::default();
    let r = solve(
        &sc.base,
        &sc.rover,
        &orb,
        BASE,
        &o,
        Some(&mut atx),
        &fcn,
        None,
        &tin,
    )
    .unwrap()
    .0;
    assert!(
        r.notes.iter().any(|n| n.contains("left out")),
        "{:?}",
        r.notes
    );
    assert!(r.fixed, "{:?}", r.fix);
    let short = &r.fix["short"];
    assert_eq!(short["seeded"], true);
    let with = short["found_with"]["sats"].as_u64().unwrap();
    let own = short["sats"].as_u64().unwrap();
    assert!(
        with >= 12 && own < 12,
        "found with {with}, computed with {own}"
    );
    let (h, u) = error_mm(&sc, &r);
    assert!(h < 8.0 && u < 15.0, "off by {h:.1} mm, {u:.1} mm up");
}

#[test]
fn in_the_open_the_usual_fix_stands() {
    let sc = scene(26.0, &ALL, 0.0, 5);
    let r = run(&sc, &Options::default());
    assert!(r.fixed, "{:?}", r.fix);
    assert_ne!(r.fix["mode"], "short-line search");
    assert!(r.fix.get("short").is_none());
}

#[test]
fn a_few_minutes_under_trees_are_refused() {
    // under the 600 s the usual fix asks of an arc too: nothing to tell the candidates apart by
    let sc = scene(6.0, &ALL, 6.0, 7);
    let r = run(&sc, &Options::default());
    assert!(!r.fixed, "{:?}", r.fix);
    assert_eq!(r.fix["short"]["status"], "refused");
}

#[test]
fn a_long_line_is_left_to_the_usual_fix() {
    let sc = scene(26.0, &ALL, 6.0, 7);
    let mut o = Options::default();
    o.short_km = 0.2;
    let r = run(&sc, &o);
    assert!(r.fix.get("short").is_none());
}
