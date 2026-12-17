//! The short-line search: an integer fix for a short baseline whose arcs are too broken for the usual one
//! (a rover under trees: a new arc every few epochs, code metres off).
//!
//! The usual fix needs each arc's float ambiguity, and a short arc's float ambiguity is its code. Here
//! nothing is estimated per arc. On a short line the between-receiver single difference of one phase,
//! less the modelled range, is a whole number of cycles plus a term every satellite of the same system
//! and frequency shares at that epoch (the receiver clocks). So at the right rover position the phases of
//! such a group agree in their fractional part, epoch by epoch, whatever the cycle slips were; at a wrong
//! position they scatter. The search scores positions by that agreement:
//!
//! 1. a coarse grid around the float position on the wide lanes (L1 − L2: a wavelength near 0.8 m, so a
//!    6 cm grid does not miss a peak); the same around the code-only position when that is over a metre
//!    from the float one (broken arcs can leave the float metres off);
//! 2. a fine grid on L1 and L2 themselves around each wide-lane peak;
//! 3. each candidate climbed to its own top of the agreement, then least squares from the best, each
//!    phase taken to its nearest whole cycle;
//! 4. validation: the best position must stand clear of the next one over the whole session, and beat
//!    every other candidate in each half and each quarter of the session on its own. A wrong set of
//!    whole cycles can agree for some minutes while the satellites have moved little; it does not stay
//!    the best through all of the session.
//!
//! No code, no arcs and no ionosphere: the line must be short (`Options::short_km`). GLONASS is left out
//! (its satellites do not share a wavelength, so they do not share the clock term in cycles). With few
//! satellites the search refuses more often than it fixes: seven is the least it takes. So when systems
//! were left out for want of antenna calibrations at both ends and the rest do not pass, the solve runs
//! the search with every system (which position the phases agree on does not hang on millimetres of phase
//! center) and then computes that position from the calibrated systems alone (`Options::short_seed`).

use std::collections::BTreeSet;

use rayon::prelude::*;
use serde_json::{Map, Value};

use crate::dump::jround;
use crate::linalg::{DMat, mat3_mul, mat3_t, mat3_vec, mat3t_vec, norm3};
use crate::nputil::median;
use crate::solve::Ctx;

/// A phase counts as agreeing when it is within this of a whole cycle (after the group's common term).
const NEAR: f64 = 0.15;
/// The coarse (wide-lane) grid step, m.
const COARSE_STEP: f64 = 0.06;
/// The fine grid step, m.
const FINE_STEP: f64 = 0.015;
/// The fine grid's half-width around a wide-lane peak, m.
const FINE_HALF: f64 = 0.15;
/// Wide-lane peaks taken to the fine grid.
const COARSE_PEAKS: usize = 24;
/// Candidates taken to least squares.
const CANDIDATES: usize = 24;
/// Phases the candidates are climbed and compared on (a longer session is thinned by epoch).
const MID_PHASES: usize = 20_000;
/// Time blocks of the validation.
const BLOCKS: usize = 4;
/// The code-only position is searched around too when it is this far from the float position, m.
const CODE_APART: f64 = 1.0;
/// A code-only position farther than this from the float position is not a place to search, m.
const CODE_FAR: f64 = 50.0;

/// A fix found by the search.
#[derive(Debug, Clone)]
pub struct ShortFix {
    /// Rover ARP, ECEF (m).
    pub xyz: [f64; 3],
    /// Its covariance, ECEF (m², σ0²-scaled).
    pub cov: [[f64; 3]; 3],
    /// σ0 of the least squares.
    pub s0: f64,
}

/// One single-difference phase: its epoch, column, value at the centre (cycles) and change with the
/// rover's position (cycles per metre east, north, up), and its weight.
#[derive(Debug, Clone, Copy)]
struct Ph {
    e: usize,
    j: usize,
    p: f64,
    k: [f64; 3],
    w: f64,
    lam: f64,
}

/// Phases in groups that share the receiver clock term: `groups` are ranges of `ph`.
#[derive(Debug, Clone, Default)]
struct Set {
    ph: Vec<Ph>,
    groups: Vec<(usize, usize)>,
}

impl Set {
    /// Groups `(key, epoch)` of at least two phases, in epoch order within a key.
    fn build(mut items: Vec<((char, u8, u8), Ph)>) -> Self {
        items.sort_by_key(|a| (a.0, a.1.e, a.1.j));
        let mut set = Set::default();
        let mut i = 0;
        while i < items.len() {
            let mut hi = i;
            while hi < items.len() && items[hi].0 == items[i].0 && items[hi].1.e == items[i].1.e {
                hi += 1;
            }
            if hi - i >= 2 {
                let s = set.ph.len();
                set.ph.extend(items[i..hi].iter().map(|x| x.1));
                set.groups.push((s, set.ph.len()));
            }
            i = hi;
        }
        set
    }

    /// The groups of every `stride`-th epoch.
    fn thinned(&self, stride: usize) -> Set {
        let mut out = Set::default();
        for &(s, h) in &self.groups {
            if self.ph[s].e.is_multiple_of(stride.max(1)) {
                let a = out.ph.len();
                out.ph.extend_from_slice(&self.ph[s..h]);
                out.groups.push((a, out.ph.len()));
            }
        }
        out
    }

    /// The agreement a random position gives: the mean length of a sum of `m` unit vectors of random
    /// direction, summed over the groups.
    fn null(groups: &[(usize, usize)]) -> f64 {
        groups
            .iter()
            .map(|&(s, h)| {
                let m = (h - s) as f64;
                if h - s == 2 {
                    4.0 / std::f64::consts::PI
                } else {
                    (std::f64::consts::PI * m).sqrt() / 2.0
                }
            })
            .sum()
    }

    /// The agreement at offset `d` (m east, north, up) over `groups`, from 0 (random) to 1 (every phase
    /// of every group on the same fraction).
    fn quality(&self, groups: &[(usize, usize)], d: [f64; 3]) -> f64 {
        let mut s = 0.0;
        let mut n = 0.0;
        for &(a, h) in groups {
            let (mut re, mut im) = (0.0, 0.0);
            for o in &self.ph[a..h] {
                let ph = o.p + o.k[0] * d[0] + o.k[1] * d[1] + o.k[2] * d[2];
                let (sn, cs) = (std::f64::consts::TAU * ph).sin_cos();
                re += cs;
                im += sn;
            }
            s += re.hypot(im);
            n += (h - a) as f64;
        }
        let z = Self::null(groups);
        if n - z > 0.0 { (s - z) / (n - z) } else { 0.0 }
    }

    /// The summed agreement on a grid: `n[0] × n[1] × n[2]` points of `step` from `origin` (east, north,
    /// up), as a flat array (east outermost).
    fn grid(&self, origin: [f64; 3], n: [usize; 3], step: f64) -> Vec<f64> {
        let rows: Vec<Vec<f64>> = (0..n[0] * n[1])
            .into_par_iter()
            .map(|ij| {
                let de = origin[0] + (ij / n[1]) as f64 * step;
                let dn = origin[1] + (ij % n[1]) as f64 * step;
                let mut score = vec![0.0; n[2]];
                let mut sre = vec![0.0; n[2]];
                let mut sim = vec![0.0; n[2]];
                for &(a, h) in &self.groups {
                    sre.fill(0.0);
                    sim.fill(0.0);
                    for o in &self.ph[a..h] {
                        let ph = o.p + o.k[0] * de + o.k[1] * dn + o.k[2] * origin[2];
                        let (mut im, mut re) = (std::f64::consts::TAU * ph).sin_cos();
                        let (ri, rr) = (std::f64::consts::TAU * o.k[2] * step).sin_cos();
                        for k in 0..n[2] {
                            sre[k] += re;
                            sim[k] += im;
                            let t = re * rr - im * ri;
                            im = re * ri + im * rr;
                            re = t;
                        }
                    }
                    for k in 0..n[2] {
                        score[k] += sre[k].hypot(sim[k]);
                    }
                }
                score
            })
            .collect();
        rows.into_iter().flatten().collect()
    }
}

/// The highest local maxima of a grid, at least `apart` cells from one another: `(score, [i, j, k])`.
fn peaks(score: &[f64], n: [usize; 3], count: usize, apart: f64) -> Vec<(f64, [usize; 3])> {
    let at = |i: usize, j: usize, k: usize| score[(i * n[1] + j) * n[2] + k];
    let mut tops: Vec<(f64, [usize; 3])> = Vec::new();
    for i in 0..n[0] {
        for j in 0..n[1] {
            for k in 0..n[2] {
                let v = at(i, j, k);
                let mut top = true;
                'nb: for a in i.saturating_sub(1)..(i + 2).min(n[0]) {
                    for b in j.saturating_sub(1)..(j + 2).min(n[1]) {
                        for c in k.saturating_sub(1)..(k + 2).min(n[2]) {
                            if at(a, b, c) > v {
                                top = false;
                                break 'nb;
                            }
                        }
                    }
                }
                if top {
                    tops.push((v, [i, j, k]));
                }
            }
        }
    }
    tops.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    let mut out: Vec<(f64, [usize; 3])> = Vec::new();
    for t in tops {
        let far = out.iter().all(|o| {
            let d: f64 = (0..3)
                .map(|c| (o.1[c] as f64 - t.1[c] as f64).powi(2))
                .sum();
            d.sqrt() >= apart
        });
        if far {
            out.push(t);
            if out.len() >= count {
                break;
            }
        }
    }
    out
}

/// `x` wrapped to [−0.5, 0.5).
fn wrap(x: f64) -> f64 {
    x - (x + 0.5).floor()
}

/// The least squares of one candidate.
#[derive(Debug, Clone)]
struct Lsq {
    d: [f64; 3],
    cov: [[f64; 3]; 3],
    s0: f64,
    used: usize,
    total: usize,
    rms_m: f64,
    sats: BTreeSet<usize>,
}

/// Least squares from offset `d0`: every phase goes to the whole cycle nearest to it, those farther than
/// [`NEAR`] from one are left out, and the common term of each group is eliminated. `None` when it does
/// not converge or too little agrees.
fn refine(set: &Set, d0: [f64; 3]) -> Option<Lsq> {
    let mut d = d0;
    for _ in 0..25 {
        let mut n = [[0.0; 3]; 3];
        let mut b = [0.0; 3];
        let (mut ypy, mut used, mut total, mut ngrp, mut ss) = (0.0, 0usize, 0usize, 0usize, 0.0);
        let mut sats = BTreeSet::new();
        let mut fr: Vec<f64> = Vec::new();
        for &(a, h) in &set.groups {
            let g = &set.ph[a..h];
            total += g.len();
            fr.clear();
            let (mut re, mut im) = (0.0, 0.0);
            for o in g {
                let ph = o.p + o.k[0] * d[0] + o.k[1] * d[1] + o.k[2] * d[2];
                fr.push(ph);
                let (sn, cs) = (std::f64::consts::TAU * ph).sin_cos();
                re += cs;
                im += sn;
            }
            let mut common = im.atan2(re) / std::f64::consts::TAU;
            // the common term again from the phases that agree with the first one
            let near: Vec<f64> = fr
                .iter()
                .map(|p| wrap(p - common))
                .filter(|v| v.abs() < 0.2)
                .collect();
            if near.len() < 2 {
                continue;
            }
            common += near.iter().sum::<f64>() / near.len() as f64;
            let keep: Vec<usize> = (0..g.len())
                .filter(|&i| wrap(fr[i] - common).abs() < NEAR)
                .collect();
            if keep.len() < 2 {
                continue;
            }
            let sw: f64 = keep.iter().map(|&i| g[i].w).sum();
            let rm: f64 = keep
                .iter()
                .map(|&i| g[i].w * wrap(fr[i] - common))
                .sum::<f64>()
                / sw;
            let mut km = [0.0; 3];
            for &i in &keep {
                for c in 0..3 {
                    km[c] += g[i].w * g[i].k[c] / sw;
                }
            }
            for &i in &keep {
                let r = wrap(fr[i] - common) - rm;
                let ak = [g[i].k[0] - km[0], g[i].k[1] - km[1], g[i].k[2] - km[2]];
                for c in 0..3 {
                    b[c] -= g[i].w * ak[c] * r;
                    for c2 in 0..3 {
                        n[c][c2] += g[i].w * ak[c] * ak[c2];
                    }
                }
                ypy += g[i].w * r * r;
                ss += (r * g[i].lam).powi(2);
                sats.insert(g[i].j);
            }
            used += keep.len();
            ngrp += 1;
        }
        if used < ngrp + 4 {
            return None;
        }
        let ni = crate::linalg::inv3(&n)?;
        let dd = mat3_vec(&ni, b);
        let vtpv = (ypy - (dd[0] * b[0] + dd[1] * b[1] + dd[2] * b[2])).max(0.0);
        let s0 = (vtpv / (used - ngrp - 3) as f64).sqrt();
        let mut cov = ni;
        for row in &mut cov {
            for v in row.iter_mut() {
                *v *= s0 * s0;
            }
        }
        d = [d[0] + dd[0], d[1] + dd[1], d[2] + dd[2]];
        if norm3(dd) < 3e-4 {
            return Some(Lsq {
                d,
                cov,
                s0,
                used,
                total,
                rms_m: (ss / used as f64).sqrt(),
                sats,
            });
        }
    }
    // still moving: not a stable set of whole cycles
    None
}

/// The local top of the agreement reached from `d0` by steps of 8 mm down to 1 mm: `(agreement, offset)`.
fn climb(set: &Set, d0: [f64; 3]) -> (f64, [f64; 3]) {
    let mut d = d0;
    let mut q = set.quality(&set.groups, d);
    for step in [0.008, 0.004, 0.002, 0.001] {
        for _ in 0..40 {
            let mut better: Option<(f64, [f64; 3])> = None;
            for c in 0..3 {
                for sgn in [-1.0, 1.0] {
                    let mut t = d;
                    t[c] += sgn * step;
                    let qt = set.quality(&set.groups, t);
                    if qt > better.map_or(q, |b| b.0) {
                        better = Some((qt, t));
                    }
                }
            }
            match better {
                Some((qt, t)) => {
                    q = qt;
                    d = t;
                }
                None => break,
            }
        }
    }
    (q, d)
}

/// The code-only position less the centre, east-north-up (m): the common term of each group (an epoch's
/// codes of one system) out, codes far from the rest weighted down. `None` without geometry.
fn code_offset(groups: &[Vec<(f64, [f64; 3])>]) -> Option<[f64; 3]> {
    let mut d = [0.0; 3];
    let mut scale = f64::INFINITY;
    for round in 0..8 {
        let mut n = [[0.0; 3]; 3];
        let mut b = [0.0; 3];
        let mut dev: Vec<f64> = Vec::new();
        for g in groups {
            let v: Vec<f64> = g
                .iter()
                .map(|(r, k)| r + k[0] * d[0] + k[1] * d[1] + k[2] * d[2])
                .collect();
            let med = median(&v);
            let w: Vec<f64> = v
                .iter()
                .map(|x| {
                    let a = (x - med).abs();
                    if a <= scale { 1.0 } else { scale / a }
                })
                .collect();
            let sw: f64 = w.iter().sum();
            let vm = v.iter().zip(&w).map(|(x, w)| x * w).sum::<f64>() / sw;
            let mut km = [0.0; 3];
            for ((_, k), w) in g.iter().zip(&w) {
                for c in 0..3 {
                    km[c] += w * k[c] / sw;
                }
            }
            for (i, (_, k)) in g.iter().enumerate() {
                let r = v[i] - vm;
                let ak = [k[0] - km[0], k[1] - km[1], k[2] - km[2]];
                for c in 0..3 {
                    b[c] -= w[i] * ak[c] * r;
                    for c2 in 0..3 {
                        n[c][c2] += w[i] * ak[c] * ak[c2];
                    }
                }
                dev.push((v[i] - med).abs());
            }
        }
        let dd = mat3_vec(&crate::linalg::inv3(&n)?, b);
        d = [d[0] + dd[0], d[1] + dd[1], d[2] + dd[2]];
        scale = (2.0 * median(&dev)).max(0.5);
        if round > 1 && norm3(dd) < 0.01 {
            break;
        }
    }
    d.iter().all(|v| v.is_finite()).then_some(d)
}

/// The search around the float solution `x` (the solve's parameter vector). Returns the fix when one
/// passes the validation, and the record of the attempt either way.
pub fn search(
    ctx: &mut Ctx,
    x: &[f64],
    re: &[[f64; 3]; 3],
) -> (Option<ShortFix>, Map<String, Value>) {
    let opts = ctx.opts.clone();
    let mut info = Map::new();
    let refuse = |mut info: Map<String, Value>, why: String| {
        info.insert("status".into(), Value::String("refused".into()));
        info.insert("why".into(), Value::String(why));
        (None, info)
    };
    let (ne, ns) = (ctx.ne, ctx.ns);
    let span = if ne > 0 {
        ctx.t[ne - 1] - ctx.t[0]
    } else {
        0.0
    };
    if span < opts.fix_min_s {
        return refuse(info, format!("{span:.0} s of common data"));
    }
    let (rho_b, e_b) = ctx.geom(x);
    let model = ctx.model_sd(x, &rho_b);
    let mut bands: Vec<((char, u8, u8), Ph)> = Vec::new();
    let mut wides: Vec<((char, u8, u8), Ph)> = Vec::new();
    // single-difference codes less the model, by (epoch, system): (residual m, line of sight e-n-u)
    let mut codes: std::collections::BTreeMap<(usize, char), Vec<(f64, [f64; 3])>> =
        std::collections::BTreeMap::new();
    for j in 0..ns {
        let sys = ctx.sysc[j];
        if sys == 'R' {
            continue;
        }
        let (b1, b2) = ctx.pairs[&ctx.cols[j]];
        let (l1, l2) = (ctx.lam1[j], ctx.lam2[j]);
        for e in 0..ne {
            if !ctx.valid.at(e, j) || ctx.half_sd.at(e, j) {
                continue;
            }
            let rif = ctx.obs_ph.at(e, j) - model.at(e, j);
            let g = ctx.sdgf.at(e, j) + ctx.corr_gf.at(e, j)
                - (ctx.cb.antgf.at(e, j) - ctx.ca.antgf.at(e, j));
            if !rif.is_finite() || !g.is_finite() {
                continue;
            }
            // the two phases apart, m: L1 = IF − b·GF, L2 = L1 − GF
            let r1 = rif - ctx.bif[j] * g;
            let r2 = r1 - g;
            let los = mat3_vec(re, e_b.at(e, j));
            let rc = ctx.obs_cd.at(e, j) - model.at(e, j);
            if rc.is_finite() {
                codes.entry((e, sys)).or_default().push((rc, los));
            }
            let w1 = 9.0 * l1 * l1 / ctx.var_ph.at(e, j);
            let w2 = 9.0 * l2 * l2 / ctx.var_ph.at(e, j);
            let k_of = |lam: f64| [los[0] / lam, los[1] / lam, los[2] / lam];
            let mk = |p: f64, lam: f64, w: f64| Ph {
                e,
                j,
                p,
                k: k_of(lam),
                w,
                lam,
            };
            bands.push(((sys, b1, 0), mk(r1 / l1, l1, w1)));
            bands.push(((sys, b2, 0), mk(r2 / l2, l2, w2)));
            let lw = 1.0 / (1.0 / l1 - 1.0 / l2);
            wides.push(((sys, b1, b2), mk(r1 / l1 - r2 / l2, lw, 1.0)));
        }
    }
    let band = Set::build(bands);
    let wide = Set::build(wides);
    if band.groups.len() < 40 || wide.groups.len() < 40 {
        return refuse(info, format!("{} groups of phases", band.groups.len()));
    }

    if let Some(seed) = opts.short_seed {
        return seeded(&band, x, re, seed, info, &opts);
    }

    // 1. the wide lanes on a coarse grid around the float position, and around the code-only position
    // too when that is elsewhere (broken arcs can leave the float metres off, and the codes' mean closer)
    let half = opts.short_box.max(0.5);
    let nc = (2.0 * half / COARSE_STEP).round() as usize + 1;
    let wide_thin = wide.thinned(wide.ph.len().div_ceil(1500));
    let mut centres = vec![[0.0; 3]];
    let groups: Vec<Vec<(f64, [f64; 3])>> = codes.into_values().filter(|g| g.len() >= 2).collect();
    if let Some(c) = code_offset(&groups)
        && norm3(c) > CODE_APART
        && norm3(c) < CODE_FAR
    {
        info.insert(
            "code_from_float_m".into(),
            Value::Array(c.iter().map(|v| jround(*v, 2)).collect()),
        );
        centres.push(c);
    }
    let mut wl: Vec<(f64, [f64; 3])> = Vec::new();
    for c in &centres {
        let o = [c[0] - half, c[1] - half, c[2] - half];
        let coarse = wide_thin.grid(o, [nc; 3], COARSE_STEP);
        for (v, p) in peaks(&coarse, [nc; 3], COARSE_PEAKS, 4.0) {
            wl.push((
                v,
                [
                    o[0] + p[0] as f64 * COARSE_STEP,
                    o[1] + p[1] as f64 * COARSE_STEP,
                    o[2] + p[2] as f64 * COARSE_STEP,
                ],
            ));
        }
    }

    // 2. both phases on a fine grid around each wide-lane peak
    let band_thin = band.thinned(band.ph.len().div_ceil(3000));
    let nf = (2.0 * FINE_HALF / FINE_STEP).round() as usize + 1;
    let mut fine: Vec<(f64, [f64; 3])> = Vec::new();
    for (_, c) in &wl {
        let o = [c[0] - FINE_HALF, c[1] - FINE_HALF, c[2] - FINE_HALF];
        let g = band_thin.grid(o, [nf; 3], FINE_STEP);
        for (v, p) in peaks(&g, [nf; 3], 3, 2.0) {
            fine.push((
                v,
                [
                    o[0] + p[0] as f64 * FINE_STEP,
                    o[1] + p[1] as f64 * FINE_STEP,
                    o[2] + p[2] as f64 * FINE_STEP,
                ],
            ));
        }
    }
    fine.sort_by(|a, b| b.0.total_cmp(&a.0));
    let dist = |a: [f64; 3], b: [f64; 3]| norm3([a[0] - b[0], a[1] - b[1], a[2] - b[2]]);
    let mut seeds: Vec<[f64; 3]> = Vec::new();
    for (_, p) in &fine {
        if seeds.iter().all(|s| dist(*s, *p) > 0.02) {
            seeds.push(*p);
            if seeds.len() >= CANDIDATES {
                break;
            }
        }
    }

    // 3. each seed climbed to its own top of the agreement (a different top is a different set of whole
    // cycles), then least squares from the best
    // (climbing and comparing on at most ~MID_PHASES phases: a long session does not need them all to
    // tell the candidates apart; the least squares below takes every phase)
    let full = band;
    let band = full.thinned(full.ph.len().div_ceil(MID_PHASES));
    let mut tops: Vec<(f64, [f64; 3])> = Vec::new();
    for s in &seeds {
        let (q, d) = climb(&band, *s);
        if tops.iter().all(|c| dist(c.1, d) > 0.015) {
            tops.push((q, d));
        }
    }
    tops.sort_by(|a, b| b.0.total_cmp(&a.0));
    let Some(&(_, top)) = tops.first() else {
        return refuse(info, "no candidate position".into());
    };
    let Some(best) = refine(&full, top).filter(|l| dist(l.d, top) < 0.05) else {
        return refuse(info, "no candidate position holds".into());
    };
    let q1 = band.quality(&band.groups, best.d);
    let others: Vec<(f64, [f64; 3])> = tops[1..]
        .iter()
        .copied()
        .filter(|c| dist(c.1, best.d) > 0.03)
        .collect();
    let q2 = others.first().map_or(0.0, |c| c.0);

    // 4. validation
    // the groups are in key order, not time order: blocks by epoch
    let mut by_time: Vec<(usize, usize)> = band.groups.clone();
    by_time.sort_by_key(|g| (band.ph[g.0].e, g.0));
    let mut block_q: Vec<f64> = Vec::new();
    let mut block_won = 0usize;
    for b in 0..BLOCKS {
        let g = &by_time[by_time.len() * b / BLOCKS..by_time.len() * (b + 1) / BLOCKS];
        let qb = band.quality(g, best.d);
        block_q.push(qb);
        block_won += usize::from(others.iter().all(|c| band.quality(g, c.1) < qb));
    }
    let mut half_won = 0usize;
    for b in 0..2 {
        let g = &by_time[by_time.len() * b / 2..by_time.len() * (b + 1) / 2];
        let qb = band.quality(g, best.d);
        half_won += usize::from(others.iter().all(|c| band.quality(g, c.1) < qb));
    }
    let share = best.used as f64 / best.total.max(1) as f64;
    let moved = norm3(best.d);
    info.insert("q".into(), jround(q1, 3));
    info.insert("q_next".into(), jround(q2, 3));
    info.insert(
        "q_blocks".into(),
        Value::Array(block_q.iter().map(|v| jround(*v, 3)).collect()),
    );
    info.insert(
        "won".into(),
        Value::Array(vec![Value::from(half_won), Value::from(block_won)]),
    );
    info.insert("candidates".into(), Value::from(1 + others.len()));
    info.insert(
        "phases".into(),
        Value::Array(vec![Value::from(best.used), Value::from(best.total)]),
    );
    info.insert("sats".into(), Value::from(best.sats.len()));
    info.insert("rms_mm".into(), jround(1000.0 * best.rms_m, 1));
    info.insert(
        "from_float_m".into(),
        Value::Array(best.d.iter().map(|v| jround(*v, 3)).collect()),
    );
    if let Some(c) = others.first() {
        info.insert("next_mm".into(), jround(1000.0 * dist(c.1, best.d), 0));
    }
    let edge = centres
        .iter()
        .all(|o| (0..3).any(|c| (best.d[c] - o[c]).abs() > half - 2.0 * COARSE_STEP));
    let why = if others.is_empty() {
        "no other candidate position to compare with".to_owned()
    } else if q1 < opts.short_q_min {
        format!("agreement {q1:.2} (at least {:.2})", opts.short_q_min)
    } else if q1 - q2 < opts.short_margin {
        format!(
            "agreement {q1:.2} against {q2:.2} for the next position (at least {:.2} apart)",
            opts.short_margin
        )
    } else if half_won < 2 || block_won < BLOCKS {
        format!(
            "the best position is the best in {half_won} of the 2 halves and {block_won} of the {BLOCKS} quarters of the session"
        )
    } else if share < opts.short_share_min {
        format!(
            "{:.0} % of the phases within {NEAR} cycles (at least {:.0} %)",
            100.0 * share,
            100.0 * opts.short_share_min
        )
    } else if best.sats.len() < opts.short_sats_min {
        format!(
            "{} satellites (at least {})",
            best.sats.len(),
            opts.short_sats_min
        )
    } else if edge {
        format!("{moved:.2} m from the float solution: at the edge of the search")
    } else {
        String::new()
    };
    if !why.is_empty() {
        return refuse(info, why);
    }
    info.insert("status".into(), Value::String("fixed".into()));
    let rt = mat3_t(re);
    let cov = mat3_mul(&mat3_mul(&rt, &best.cov), re);
    let off = mat3t_vec(re, best.d);
    (
        Some(ShortFix {
            xyz: [x[0] + off[0], x[1] + off[1], x[2] + off[2]],
            cov,
            s0: best.s0,
        }),
        info,
    )
}

/// The least satellites of a seeded pass (the position was found and validated with more).
const SEED_SATS: usize = 5;

/// The search of a pass that was given the position (`Options::short_seed`: found and validated by a
/// pass with every system): least squares from it on this pass's phases. It must hold there, within
/// centimetres, with the usual share of the phases agreeing.
fn seeded(
    band: &Set,
    x: &[f64],
    re: &[[f64; 3]; 3],
    seed: [f64; 3],
    mut info: Map<String, Value>,
    opts: &crate::options::Options,
) -> (Option<ShortFix>, Map<String, Value>) {
    let refuse = |mut info: Map<String, Value>, why: String| {
        info.insert("status".into(), Value::String("refused".into()));
        info.insert("why".into(), Value::String(why));
        (None, info)
    };
    info.insert("seeded".into(), Value::Bool(true));
    let d0 = mat3_vec(re, [seed[0] - x[0], seed[1] - x[1], seed[2] - x[2]]);
    let near = |l: &Lsq| norm3([l.d[0] - d0[0], l.d[1] - d0[1], l.d[2] - d0[2]]) < 0.05;
    let Some(best) = refine(band, d0).filter(near) else {
        return refuse(
            info,
            "the position found with every system does not hold on the calibrated ones".into(),
        );
    };
    let share = best.used as f64 / best.total.max(1) as f64;
    info.insert("q".into(), jround(band.quality(&band.groups, best.d), 3));
    info.insert(
        "phases".into(),
        Value::Array(vec![Value::from(best.used), Value::from(best.total)]),
    );
    info.insert("sats".into(), Value::from(best.sats.len()));
    info.insert("rms_mm".into(), jround(1000.0 * best.rms_m, 1));
    info.insert(
        "from_float_m".into(),
        Value::Array(best.d.iter().map(|v| jround(*v, 3)).collect()),
    );
    if share < opts.short_share_min {
        return refuse(
            info,
            format!(
                "{:.0} % of the phases within {NEAR} cycles (at least {:.0} %)",
                100.0 * share,
                100.0 * opts.short_share_min
            ),
        );
    }
    if best.sats.len() < SEED_SATS {
        return refuse(
            info,
            format!("{} satellites (at least {SEED_SATS})", best.sats.len()),
        );
    }
    info.insert("status".into(), Value::String("fixed".into()));
    let cov = mat3_mul(&mat3_mul(&mat3_t(re), &best.cov), re);
    let off = mat3t_vec(re, best.d);
    (
        Some(ShortFix {
            xyz: [x[0] + off[0], x[1] + off[1], x[2] + off[2]],
            cov,
            s0: best.s0,
        }),
        info,
    )
}

/// The 3 × 3 covariance as the solve's matrix type.
#[must_use]
pub fn cov_dmat(c: &[[f64; 3]; 3]) -> DMat {
    DMat {
        n: 3,
        data: c.iter().flatten().copied().collect(),
    }
}
