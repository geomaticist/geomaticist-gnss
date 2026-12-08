//! `cors-study`: the public CORS baseline study. Solves every case of `validation/cases.csv` with the
//! engine (static double-difference baselines between continuously operating reference stations) and
//! scores each vector against the published positions of both ends (`validation/truth.csv`), moved to
//! the middle of the session by their velocities.
//!
//! ```text
//! cargo run --release -p geomaticist-gnss-validation -- --data DIR --out results.csv [--jobs 4]
//!     [--region ak,hk] [--hours 1,24] [--ids 1-40] [--antex FILE] [--orbits DIR]
//! ```
//!
//! `DIR` holds what `validation/fetch.py` downloads: `DIR/<region>/<day>/<files of the case>`,
//! `DIR/orbits/<sp3>`, `DIR/antex/igs20.atx`. Writes one row per case and prints the summary per
//! region and per session length.

// Short names (x, y, m, d, r, o, c) follow the formulas and the CSV columns they stand for.
#![allow(clippy::many_single_char_names)]

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use geomaticist_gnss_core::time::{DateTime, gps_seconds};
use geomaticist_gnss_engine::models::{ecef_to_llh, enu_matrix};
use geomaticist_gnss_engine::options::Options;
use geomaticist_gnss_engine::orbits::{Broadcast, OrbitSource, Orbits};
use geomaticist_gnss_engine::tropo::TropoInputs;
use geomaticist_gnss_products::{Antex, Precise};
use geomaticist_gnss_rinex::nav::read_nav;
use geomaticist_gnss_rinex::obs::read_obs;
use serde_json::Value;

const DAYS_PER_YEAR: f64 = 365.25;

/// One row of `cases.csv`.
#[derive(Debug, Clone)]
struct Case {
    id: usize,
    region: String,
    day: String,
    base: String,
    rover: String,
    start: String,
    hours: f64,
    base_file: String,
    rover_file: String,
    nav: Vec<String>,
    sp3: String,
    systems: String,
    antex: String,
    options: String,
}

/// A published position: ARP (m), velocity (m/yr) and the epoch it refers to.
#[derive(Debug, Clone, Copy)]
struct Truth {
    xyz: [f64; 3],
    vel: [f64; 3],
    epoch_mjd: f64,
}

/// What one case gave.
#[derive(Debug, Default, Clone)]
struct Outcome {
    km: f64,
    d_enu_mm: [f64; 3],
    float_enu_mm: Option<[f64; 3]>,
    fixed: bool,
    failed: bool,
    status: String,
    ratio: Option<f64>,
    sats: String,
    read_s: f64,
    solve_s: f64,
    error: String,
}

/// Splits one CSV line (double quotes may wrap a field holding commas).
fn csv_fields(line: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut quoted = false;
    let mut chars = line.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '"' if quoted && chars.peek() == Some(&'"') => {
                cur.push('"');
                chars.next();
            }
            '"' => quoted = !quoted,
            ',' if !quoted => out.push(std::mem::take(&mut cur)),
            _ => cur.push(c),
        }
    }
    out.push(cur);
    out
}

/// Rows of a CSV file as header-keyed maps.
fn read_csv(path: &Path) -> Result<Vec<BTreeMap<String, String>>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let head = csv_fields(lines.next().ok_or("empty CSV")?);
    Ok(lines
        .map(|l| head.iter().cloned().zip(csv_fields(l)).collect())
        .collect())
}

/// Modified Julian day of a civil date (proleptic Gregorian).
fn mjd(y: i64, m: i64, d: i64) -> i64 {
    let (y, m) = if m <= 2 { (y - 1, m + 12) } else { (y, m) };
    365 * y + y / 4 - y / 100 + y / 400 + (306 * (m + 1)) / 10 + d - 679_004
}

fn ymd(s: &str) -> Result<(i64, i64, i64), String> {
    let p: Vec<i64> = s
        .split('-')
        .map(str::parse)
        .collect::<Result<_, _>>()
        .map_err(|e| format!("date {s:?}: {e}"))?;
    match p[..] {
        [y, m, d] => Ok((y, m, d)),
        _ => Err(format!("date {s:?}: YYYY-MM-DD expected")),
    }
}

fn hhmm_hours(s: &str) -> Result<f64, String> {
    let (h, m) = s.split_once(':').ok_or(format!("start {s:?}: HH:MM"))?;
    let h: f64 = h.parse().map_err(|e| format!("start {s:?}: {e}"))?;
    let m: f64 = m.parse().map_err(|e| format!("start {s:?}: {e}"))?;
    Ok(h + m / 60.0)
}

impl Truth {
    /// The position at `mjd` (days): the published one moved by its velocity.
    fn at(&self, mjd: f64) -> [f64; 3] {
        let dt = (mjd - self.epoch_mjd) / DAYS_PER_YEAR;
        std::array::from_fn(|i| self.xyz[i] + self.vel[i] * dt)
    }
}

fn load_cases(path: &Path) -> Result<Vec<Case>, String> {
    read_csv(path)?
        .into_iter()
        .map(|r| {
            let g = |k: &str| r.get(k).cloned().unwrap_or_default();
            Ok(Case {
                id: g("id").parse().map_err(|e| format!("id: {e}"))?,
                region: g("region"),
                day: g("day"),
                base: g("base"),
                rover: g("rover"),
                start: g("start"),
                hours: g("hours").parse().map_err(|e| format!("hours: {e}"))?,
                base_file: g("base_file"),
                rover_file: g("rover_file"),
                nav: g("nav")
                    .split(';')
                    .filter(|s| !s.is_empty())
                    .map(str::to_owned)
                    .collect(),
                sp3: g("sp3"),
                systems: g("systems"),
                antex: g("antex"),
                options: g("options"),
            })
        })
        .collect()
}

/// Truth keyed by (region, station, day); an empty day serves every day.
fn load_truth(path: &Path) -> Result<BTreeMap<(String, String, String), Truth>, String> {
    let mut out = BTreeMap::new();
    for r in read_csv(path)? {
        let f = |k: &str| -> Result<f64, String> {
            r.get(k)
                .ok_or(format!("truth: no column {k}"))?
                .parse()
                .map_err(|e| format!("truth {k}: {e}"))
        };
        let (y, m, d) = ymd(&r["epoch"])?;
        #[allow(clippy::cast_precision_loss)]
        let t = Truth {
            xyz: [f("x")?, f("y")?, f("z")?],
            vel: [f("vx")?, f("vy")?, f("vz")?],
            epoch_mjd: mjd(y, m, d) as f64,
        };
        out.insert(
            (r["region"].clone(), r["station"].clone(), r["day"].clone()),
            t,
        );
    }
    Ok(out)
}

struct Inputs<'a> {
    data: &'a Path,
    orbits: &'a Path,
    antex: &'a BTreeMap<String, Antex>,
    truth: &'a BTreeMap<(String, String, String), Truth>,
}

fn truth_of(inp: &Inputs, c: &Case, st: &str) -> Result<Truth, String> {
    let k = |day: &str| (c.region.clone(), st.to_owned(), day.to_owned());
    inp.truth
        .get(&k(&c.day))
        .or_else(|| inp.truth.get(&k("")))
        .copied()
        .ok_or(format!("no truth for {st} on {}", c.day))
}

fn options_of(c: &Case) -> Result<Options, String> {
    let mut ov = serde_json::to_value(Options::default()).map_err(|e| e.to_string())?;
    if !c.options.trim().is_empty() {
        let over: serde_json::Map<String, Value> =
            serde_json::from_str(&c.options).map_err(|e| format!("options: {e}"))?;
        for (k, v) in over {
            if ov.get(&k).is_none() {
                return Err(format!("options: unknown field {k:?}"));
            }
            ov[k] = v;
        }
    }
    let mut o: Options = serde_json::from_value(ov).map_err(|e| e.to_string())?;
    o.systems.clone_from(&c.systems);
    Ok(o)
}

/// Solves one case and scores it.
#[allow(clippy::too_many_lines)]
fn run_case(inp: &Inputs, c: &Case) -> Result<Outcome, String> {
    let (y, m, d) = ymd(&c.day)?;
    let h0 = hhmm_hours(&c.start)?;
    let day0 = DateTime::new(y, m, d, 0, 0, 0).ok_or(format!("bad day {}", c.day))?;
    let t0 = gps_seconds(&day0) + h0 * 3600.0;
    let t1 = t0 + c.hours * 3600.0 - 1.0;
    #[allow(clippy::cast_precision_loss)]
    let mid_mjd = mjd(y, m, d) as f64 + (h0 + c.hours / 2.0) / 24.0;
    let tb = truth_of(inp, c, &c.base)?.at(mid_mjd);
    let tr = truth_of(inp, c, &c.rover)?.at(mid_mjd);

    let folder = inp.data.join(&c.region).join(&c.day);
    let t_read = Instant::now();
    let base = read_obs(
        &folder.join(&c.base_file),
        &c.base,
        Some(t0),
        Some(t1),
        &c.systems,
    )
    .map_err(|e| e.to_string())?;
    let rover = read_obs(
        &folder.join(&c.rover_file),
        &c.rover,
        Some(t0),
        Some(t1),
        &c.systems,
    )
    .map_err(|e| e.to_string())?;
    if base.t.is_empty() || rover.t.is_empty() {
        return Err("no observations in the window".into());
    }
    // The order of the Python study: the day's GPS + GLONASS broadcast files, then the precise
    // orbits (for the satellites those files lack), then the IGS mixed broadcast file.
    let (main_nav, mixed_nav): (Vec<_>, Vec<_>) = c.nav.iter().partition(|n| !n.contains("BRDC00"));
    let nav = read_nav(&main_nav.iter().map(|n| folder.join(n)).collect::<Vec<_>>());
    if let Some((name, why)) = nav.bad.first() {
        return Err(format!("navigation file {name}: {why}"));
    }
    let fcn = nav.glo_fcn();
    let mut srcs = vec![OrbitSource::Broadcast(Broadcast::new(nav))];
    if !c.sp3.is_empty() {
        let p = Precise::open(&[inp.orbits.join(&c.sp3)], &[] as &[PathBuf])
            .map_err(|e| e.to_string())?;
        srcs.push(OrbitSource::Precise(p));
    }
    if !mixed_nav.is_empty() {
        let mixed = read_nav(&mixed_nav.iter().map(|n| folder.join(n)).collect::<Vec<_>>());
        srcs.push(OrbitSource::Broadcast(Broadcast::new(mixed)));
    }
    let orb = Orbits::new(srcs);
    let mut atx = inp
        .antex
        .get(&c.antex)
        .cloned()
        .ok_or(format!("ANTEX {} not loaded", c.antex))?;
    let opts = options_of(c)?;
    let read_s = t_read.elapsed().as_secs_f64();
    let tropo = TropoInputs {
        gpt3: None,
        orography: None,
        vmf3: &[],
    };
    let (res, _) = geomaticist_gnss_engine::solve(
        &base,
        &rover,
        &orb,
        tb,
        &opts,
        Some(&mut atx),
        &fcn,
        Some(rover.approx),
        &tropo,
    )
    .map_err(|e| e.to_string())?;

    let (lat, lon, _) = ecef_to_llh(tb);
    let r = enu_matrix(lat, lon);
    let truth_vec: [f64; 3] = std::array::from_fn(|i| tr[i] - tb[i]);
    let enu_mm = |v: [f64; 3]| -> [f64; 3] {
        let d: [f64; 3] = std::array::from_fn(|i| v[i] - truth_vec[i]);
        std::array::from_fn(|i| 1000.0 * (0..3).map(|j| r[i][j] * d[j]).sum::<f64>())
    };
    let fx = &res.fix;
    Ok(Outcome {
        km: truth_vec.iter().map(|x| x * x).sum::<f64>().sqrt() / 1000.0,
        d_enu_mm: enu_mm(res.vector),
        float_enu_mm: res.vector_float.map(enu_mm),
        fixed: res.fixed,
        failed: res.failed,
        status: fx
            .get("status")
            .and_then(Value::as_str)
            .unwrap_or_default()
            .to_owned(),
        ratio: fx.get("ratio").and_then(Value::as_f64),
        sats: res
            .sats
            .iter()
            .map(|(k, v)| format!("{k}{}", v.len()))
            .collect::<Vec<_>>()
            .join(" "),
        read_s,
        solve_s: res.seconds,
        error: String::new(),
    })
}

/// Percentile with linear interpolation between order statistics (numpy's default).
fn percentile(v: &[f64], p: f64) -> Option<f64> {
    if v.is_empty() {
        return None;
    }
    let mut s = v.to_vec();
    s.sort_by(f64::total_cmp);
    #[allow(clippy::cast_precision_loss)]
    let x = p / 100.0 * (s.len() - 1) as f64;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let i = x.floor() as usize;
    let j = (i + 1).min(s.len() - 1);
    #[allow(clippy::cast_precision_loss)]
    Some(s[i] + (s[j] - s[i]) * (x - i as f64))
}

fn f1(x: Option<f64>) -> String {
    x.map_or_else(|| "-".into(), |v| format!("{v:.1}"))
}

/// One summary line over a group of cases.
fn summary_line(label: &str, rows: &[(&Case, &Outcome)]) -> String {
    let ran: Vec<_> = rows.iter().filter(|(_, o)| o.error.is_empty()).collect();
    let solved: Vec<_> = ran.iter().filter(|(_, o)| !o.failed).collect();
    let h: Vec<f64> = solved
        .iter()
        .map(|(_, o)| o.d_enu_mm[0].hypot(o.d_enu_mm[1]))
        .collect();
    let u: Vec<f64> = solved.iter().map(|(_, o)| o.d_enu_mm[2].abs()).collect();
    let fixed = ran.iter().filter(|(_, o)| o.fixed).count();
    #[allow(clippy::cast_precision_loss)]
    let rate = if ran.is_empty() {
        "-".to_owned()
    } else {
        format!("{:.0}%", 100.0 * fixed as f64 / ran.len() as f64)
    };
    format!(
        "{label:<10} {:>5} {:>6} {:>6} {:>5} | {:>6} {:>6} | {:>6} {:>6}",
        rows.len(),
        solved.len(),
        rows.len() - ran.len(),
        rate,
        f1(percentile(&h, 50.0)),
        f1(percentile(&h, 90.0)),
        f1(percentile(&u, 50.0)),
        f1(percentile(&u, 90.0)),
    )
}

fn summary(rows: &[(&Case, &Outcome)]) -> String {
    let head = format!(
        "{:<10} {:>5} {:>6} {:>6} {:>5} | {:>6} {:>6} | {:>6} {:>6}\n",
        "group", "cases", "solved", "errors", "fixed", "H med", "H p90", "|U|med", "|U|p90"
    );
    let mut s = String::from(
        "By region (mm; solved = ran and not failed; fixed share of those that ran)\n",
    );
    s += &head;
    let mut regions: Vec<&str> = rows.iter().map(|(c, _)| c.region.as_str()).collect();
    regions.dedup();
    let mut seen = Vec::new();
    for r in regions {
        if seen.contains(&r) {
            continue;
        }
        seen.push(r);
        let g: Vec<_> = rows
            .iter()
            .filter(|(c, _)| c.region == r)
            .copied()
            .collect();
        let _ = writeln!(s, "{}", summary_line(r, &g));
    }
    let _ = writeln!(s, "{}", summary_line("all", rows));
    s += "\nBy session length\n";
    s += &head;
    let mut hours: Vec<f64> = rows.iter().map(|(c, _)| c.hours).collect();
    hours.sort_by(f64::total_cmp);
    hours.dedup();
    for h in hours {
        let g: Vec<_> = rows
            .iter()
            .filter(|(c, _)| (c.hours - h).abs() < 1e-9)
            .copied()
            .collect();
        let _ = writeln!(s, "{}", summary_line(&format!("{h} h"), &g));
    }
    s
}

fn csv_row(c: &Case, o: &Outcome) -> String {
    let e = o.d_enu_mm;
    let fl = o.float_enu_mm.map_or_else(
        || ",,".to_owned(),
        |f| format!("{:.1},{:.1},{:.1}", f[0], f[1], f[2]),
    );
    let num = o.error.is_empty();
    let v = |x: f64| {
        if num {
            format!("{x:.1}")
        } else {
            String::new()
        }
    };
    format!(
        "{},{},{},{}-{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},\"{}\"",
        c.id,
        c.region,
        c.day,
        c.base,
        c.rover,
        c.start,
        c.hours,
        if num {
            format!("{:.2}", o.km)
        } else {
            String::new()
        },
        v(e[0]),
        v(e[1]),
        v(e[2]),
        v(e[0].hypot(e[1])),
        fl,
        u8::from(o.fixed),
        u8::from(o.failed),
        o.status,
        o.ratio.map_or_else(String::new, |r| format!("{r:.2}")),
        o.sats,
        if num {
            format!("{:.2}", o.read_s)
        } else {
            String::new()
        },
        if num {
            format!("{:.2}", o.solve_s)
        } else {
            String::new()
        },
        o.error.replace('"', "'"),
    )
}

const HEADER: &str = "id,region,day,line,start,hours,km,dE_mm,dN_mm,dU_mm,dH_mm,float_dE_mm,float_dN_mm,\
float_dU_mm,fixed,failed,fix_status,ratio,sats,read_s,solve_s,error";

struct Args {
    data: PathBuf,
    out: PathBuf,
    jobs: usize,
    cases: PathBuf,
    truth: PathBuf,
    antex: Option<PathBuf>,
    orbits: Option<PathBuf>,
    regions: Vec<String>,
    hours: Vec<f64>,
    ids: Option<(usize, usize)>,
}

fn parse_args() -> Result<Args, String> {
    let here = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut a = Args {
        data: PathBuf::new(),
        out: PathBuf::from("results.csv"),
        jobs: 4,
        cases: here.join("cases.csv"),
        truth: here.join("truth.csv"),
        antex: None,
        orbits: None,
        regions: Vec::new(),
        hours: Vec::new(),
        ids: None,
    };
    let mut it = std::env::args().skip(1);
    while let Some(k) = it.next() {
        let mut v = || it.next().ok_or(format!("{k} needs a value"));
        match k.as_str() {
            "--data" => a.data = v()?.into(),
            "--out" => a.out = v()?.into(),
            "--jobs" => a.jobs = v()?.parse().map_err(|e| format!("--jobs: {e}"))?,
            "--cases" => a.cases = v()?.into(),
            "--truth" => a.truth = v()?.into(),
            "--antex" => a.antex = Some(v()?.into()),
            "--orbits" => a.orbits = Some(v()?.into()),
            "--region" => a.regions = v()?.split(',').map(str::to_owned).collect(),
            "--hours" => {
                a.hours = v()?
                    .split(',')
                    .map(str::parse)
                    .collect::<Result<_, _>>()
                    .map_err(|e| format!("--hours: {e}"))?;
            }
            "--ids" => {
                let s = v()?;
                let (lo, hi) = s.split_once('-').unwrap_or((&s, &s));
                a.ids = Some((
                    lo.parse().map_err(|e| format!("--ids: {e}"))?,
                    hi.parse().map_err(|e| format!("--ids: {e}"))?,
                ));
            }
            "--show-options" => {
                // the engine's default options (every case runs with these plus its own overrides)
                let o = serde_json::to_string_pretty(&Options::default()).unwrap_or_default();
                println!("{o}");
                std::process::exit(0);
            }
            "-h" | "--help" => {
                return Err("usage: cors-study --data DIR [--out results.csv] [--jobs 4] [--region ak,hk] \
                            [--hours 1,24] [--ids 1-40] [--antex FILE] [--orbits DIR] [--cases F] [--truth F]"
                    .into());
            }
            _ => return Err(format!("unknown argument {k}")),
        }
    }
    if a.data.as_os_str().is_empty() {
        return Err("--data DIR is required".into());
    }
    Ok(a)
}

fn main() -> std::process::ExitCode {
    match run() {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            std::process::ExitCode::FAILURE
        }
    }
}

fn run() -> Result<(), String> {
    let a = parse_args()?;
    let t_all = Instant::now();
    let cases: Vec<Case> = load_cases(&a.cases)?
        .into_iter()
        .filter(|c| a.regions.is_empty() || a.regions.contains(&c.region))
        .filter(|c| a.hours.is_empty() || a.hours.iter().any(|h| (h - c.hours).abs() < 1e-9))
        .filter(|c| a.ids.is_none_or(|(lo, hi)| (lo..=hi).contains(&c.id)))
        .collect();
    let truth = load_truth(&a.truth)?;
    let mut antex = BTreeMap::new();
    for c in &cases {
        if !antex.contains_key(&c.antex) {
            let p = a
                .antex
                .clone()
                .unwrap_or_else(|| a.data.join("antex").join(&c.antex));
            antex.insert(c.antex.clone(), Antex::open(&p).map_err(|e| e.to_string())?);
        }
    }
    let orbits = a.orbits.clone().unwrap_or_else(|| a.data.join("orbits"));
    let inp = Inputs {
        data: &a.data,
        orbits: &orbits,
        antex: &antex,
        truth: &truth,
    };
    eprintln!("{} cases, {} at a time", cases.len(), a.jobs);
    let next = AtomicUsize::new(0);
    let done = AtomicUsize::new(0);
    let results: Mutex<Vec<Option<Outcome>>> = Mutex::new(vec![None; cases.len()]);
    std::thread::scope(|s| {
        for _ in 0..a.jobs.max(1) {
            s.spawn(|| {
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    let Some(c) = cases.get(i) else { break };
                    let o = run_case(&inp, c).unwrap_or_else(|e| Outcome {
                        error: e,
                        ..Outcome::default()
                    });
                    let n = done.fetch_add(1, Ordering::Relaxed) + 1;
                    eprintln!(
                        "[{n}/{}] {} {} {}-{} {} {} h: {}",
                        cases.len(),
                        c.region,
                        c.day,
                        c.base,
                        c.rover,
                        c.start,
                        c.hours,
                        if o.error.is_empty() {
                            format!(
                                "dE {:.1} dN {:.1} dU {:.1} mm, {}, {:.1} s",
                                o.d_enu_mm[0], o.d_enu_mm[1], o.d_enu_mm[2], o.status, o.solve_s
                            )
                        } else {
                            format!("error: {}", o.error)
                        }
                    );
                    if let Ok(mut r) = results.lock() {
                        r[i] = Some(o);
                    }
                }
            });
        }
    });
    let results = results.into_inner().map_err(|e| e.to_string())?;
    let rows: Vec<(&Case, &Outcome)> = cases
        .iter()
        .zip(results.iter())
        .filter_map(|(c, o)| o.as_ref().map(|o| (c, o)))
        .collect();
    let mut text = String::from(HEADER);
    text.push('\n');
    for (c, o) in &rows {
        text += &csv_row(c, o);
        text.push('\n');
    }
    std::fs::write(&a.out, text).map_err(|e| format!("{}: {e}", a.out.display()))?;
    println!("{}", summary(&rows));
    let solve: f64 = rows.iter().map(|(_, o)| o.solve_s).sum();
    let read: f64 = rows.iter().map(|(_, o)| o.read_s).sum();
    println!(
        "time: solve {solve:.0} s + read {read:.0} s summed over cases; wall {:.0} s with {} jobs",
        t_all.elapsed().as_secs_f64(),
        a.jobs
    );
    println!("wrote {}", a.out.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn csv_quotes_and_commas() {
        assert_eq!(csv_fields(r#"a,"b, c",d"#), vec!["a", "b, c", "d"]);
        assert_eq!(csv_fields(r#""say ""hi""",x"#), vec![r#"say "hi""#, "x"]);
    }

    #[test]
    fn mjd_and_motion() {
        assert_eq!(mjd(2000, 1, 1), 51_544);
        assert_eq!(mjd(2020, 1, 1), 58_849);
        let t = Truth {
            xyz: [1.0, 2.0, 3.0],
            vel: [0.01, -0.02, 0.0],
            #[allow(clippy::cast_precision_loss)]
            epoch_mjd: mjd(2020, 1, 1) as f64,
        };
        let p = t.at(58_849.0 + 2.0 * DAYS_PER_YEAR);
        assert!((p[0] - 1.02).abs() < 1e-12 && (p[1] - 1.96).abs() < 1e-12);
    }

    #[test]
    fn percentile_matches_numpy_linear() {
        let v = [5.0, 1.0, 3.0, 2.0, 4.0];
        assert_eq!(percentile(&v, 50.0), Some(3.0));
        assert!((percentile(&v, 90.0).unwrap() - 4.6).abs() < 1e-12);
        assert_eq!(percentile(&[], 50.0), None);
    }

    #[test]
    fn times() {
        assert!((hhmm_hours("16:30").unwrap() - 16.5).abs() < 1e-12);
        assert!(ymd("2024-9").is_err());
    }
}
