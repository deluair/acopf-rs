//! Sparse W-space relaxations. See Coffrin, Hijazi and Van Hentenryck,
//! https://arxiv.org/abs/1502.07847, models 4 and 5.
use crate::{Case, Kind, Solution};
use clarabel::{algebra::CscMatrix, solver::*};
use std::{
    collections::BTreeMap,
    f64::consts::{FRAC_PI_2, PI, TAU},
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Relaxation {
    Socp,
    Qc,
}

type Term = (usize, f64);
#[derive(Default)]
struct Program {
    q: Vec<f64>,
    rows: Vec<usize>,
    cols: Vec<usize>,
    values: Vec<f64>,
    rhs: Vec<f64>,
    cones: Vec<SupportedConeT<f64>>,
}
#[derive(Clone, Copy)]
struct Interval {
    id: usize,
    lo: f64,
    hi: f64,
}

impl Program {
    fn var(&mut self) -> usize {
        self.q.push(0.);
        self.q.len() - 1
    }
    fn bounded(&mut self, lo: f64, hi: f64) -> Interval {
        let id = self.var();
        if lo == hi {
            self.eq(&[(id, 1.)], hi);
        } else {
            self.le(&[(id, 1.)], hi);
            self.le(&[(id, -1.)], -lo);
        }
        Interval { id, lo, hi }
    }
    fn add(&mut self, row: usize, terms: &[Term], factor: f64) {
        for &(j, x) in terms {
            if x != 0. {
                self.rows.push(row);
                self.cols.push(j);
                self.values.push(factor * x);
            }
        }
    }
    fn eq(&mut self, terms: &[Term], b: f64) -> usize {
        let row = self.rhs.len();
        self.cones.push(ZeroConeT(1));
        self.add(row, terms, 1.);
        self.rhs.push(b);
        row
    }
    fn le(&mut self, terms: &[Term], b: f64) {
        self.cones.push(NonnegativeConeT(1));
        self.add(self.rhs.len(), terms, 1.);
        self.rhs.push(b);
    }
    // Clarabel uses Ax+s=b. Each cone component below specifies s directly.
    fn soc(&mut self, parts: &[(f64, &[Term])]) {
        self.cones.push(SecondOrderConeT(parts.len()));
        for &(b, terms) in parts {
            self.add(self.rhs.len(), terms, -1.);
            self.rhs.push(b);
        }
    }
    // y >= x^2 iff ||(2x,y-1)|| <= y+1.
    fn square(&mut self, x: usize, y: usize) {
        self.soc(&[(1., &[(y, 1.)]), (0., &[(x, 2.)]), (-1., &[(y, 1.)])]);
    }
    fn product(&mut self, z: usize, x: Interval, y: Interval) {
        for (a, b, sign) in [
            (x.lo, y.lo, 1.),
            (x.hi, y.hi, 1.),
            (x.lo, y.hi, -1.),
            (x.hi, y.lo, -1.),
        ] {
            self.le(
                &[(y.id, sign * a), (x.id, sign * b), (z, -sign)],
                sign * a * b,
            );
        }
    }
    fn trig(&mut self, d: usize, lo: f64, hi: f64) -> (Interval, Interval) {
        let m = lo.abs().max(hi.abs());
        if m > FRAC_PI_2 {
            // No small-angle hypothesis on networks with missing angle limits.
            let c = self.bounded(-1., 1.);
            let s = self.bounded(-1., 1.);
            self.soc(&[(1., &[]), (0., &[(c.id, 1.)]), (0., &[(s.id, 1.)])]);
            return (c, s);
        }
        let c = self.bounded(m.cos(), lo.max(0.).max(-hi).cos());
        let s = self.bounded(lo.sin(), hi.sin());
        if hi > lo {
            let h = m / 2.;
            let a = h.cos();
            let b = h.sin() - a * h;
            self.le(&[(s.id, 1.), (d, -a)], b);
            self.le(&[(s.id, -1.), (d, a)], b);
            let mid = (lo + hi) / 2.;
            let half = (hi - lo) / 2.;
            let chord = half.sin() / half;
            if lo >= 0. || hi <= 0. {
                let k = mid.cos() * chord;
                let sign = if lo >= 0. { 1. } else { -1. };
                self.le(&[(d, k * sign), (s.id, -sign)], (k * lo - lo.sin()) * sign);
            }
            let k = -mid.sin() * chord;
            self.le(&[(d, k), (c.id, -1.)], k * lo - lo.cos());
            // cos(d) <= 1 - (1-cos(m)) d^2 / m^2.
            let t = self.var();
            self.square(d, t);
            self.le(&[(c.id, 1.), (t, 2. * (h.sin() / m).powi(2))], 1.);
        }
        (c, s)
    }
}

/// Returns the numerical dual objective as cost and balance multipliers in
/// currency per MW or MVAr (per cost period). SOCP has no bus-angle variables.
/// Neither relaxed dispatch nor QC angles certify a feasible AC point.
pub fn relax(case: &Case, model: Relaxation) -> Result<Solution, String> {
    case.validate()?;
    let mut a = Program::default();
    let mut w = Vec::new();
    let mut v = Vec::new();
    let mut theta = Vec::new();
    let mut balances = Vec::new();
    for bus in &case.buses {
        let u = a.bounded(bus.vmin.powi(2), bus.vmax.powi(2)).id;
        w.push(u);
        let p = a.eq(&[(u, bus.gs)], -bus.pd);
        let q = a.eq(&[(u, -bus.bs)], -bus.qd);
        balances.push((p, q));
        if model == Relaxation::Qc {
            let mag = a.bounded(bus.vmin, bus.vmax);
            a.square(mag.id, u);
            a.le(
                &[(u, 1.), (mag.id, -bus.vmin - bus.vmax)],
                -bus.vmin * bus.vmax,
            );
            v.push(mag);
            let t = a.var();
            theta.push(t);
            if bus.kind == Kind::Slack {
                a.eq(&[(t, 1.)], bus.va);
            }
        }
    }
    let mut pg = Vec::new();
    let mut qg = Vec::new();
    let mut offset = 0.;
    let mut diag = Vec::new();
    let mut vals = Vec::new();
    let scale = case
        .gens
        .iter()
        .fold(1_f64, |s, g| s.max(g.c1.abs()).max(g.c2.abs()));
    for g in &case.gens {
        if g.c2 < 0. {
            return Err("conic model requires convex generation costs".into());
        }
        let p = a.bounded(g.pmin, g.pmax).id;
        let q = a.bounded(g.qmin, g.qmax).id;
        pg.push(p);
        qg.push(q);
        let (rp, rq) = balances[g.bus];
        a.add(rp, &[(p, -1.)], 1.);
        a.add(rq, &[(q, -1.)], 1.);
        a.q[p] = g.c1 / scale;
        offset += g.c0;
        if g.c2 > 0. {
            diag.push(p);
            vals.push(2. * g.c2 / scale);
        }
    }
    // Parallel circuits, including opposite orientations, share a single Wij.
    let mut edges = BTreeMap::new();
    for line in &case.branches {
        let (i, j) = (line.f, line.t);
        let (r, s) = *edges.entry((i.min(j), i.max(j))).or_insert_with(|| {
            let r = a.var();
            let s = a.var();
            a.soc(&[
                (0., &[(w[i], 1.), (w[j], 1.)]),
                (0., &[(r, 2.)]),
                (0., &[(s, 2.)]),
                (0., &[(w[i], 1.), (w[j], -1.)]),
            ]);
            (r, s)
        });
        let orientation = if i < j { 1. } else { -1. };
        let (lo, hi) = (line.amin, line.amax);
        if lo > -TAU && hi < TAU && hi - lo <= PI {
            a.le(&[(r, lo.sin()), (s, -orientation * lo.cos())], 0.);
            a.le(&[(r, -hi.sin()), (s, orientation * hi.cos())], 0.);
            // Project the annular sector onto its angular bisector.
            let mid = (lo + hi) / 2.;
            let radius = case.buses[i].vmin * case.buses[j].vmin;
            a.le(
                &[(r, -mid.cos()), (s, -orientation * mid.sin())],
                -radius * ((hi - lo) / 2.).cos(),
            );
        }
        if model == Relaxation::Qc {
            // Align the angle difference with the canonical W orientation.
            let (i, j, lo, hi) = if i < j {
                (i, j, lo, hi)
            } else {
                (j, i, -hi, -lo)
            };
            let d = a.var();
            a.eq(&[(d, 1.), (theta[i], -1.), (theta[j], 1.)], 0.);
            if lo > -TAU {
                a.le(&[(d, -1.)], -lo)
            }
            if hi < TAU {
                a.le(&[(d, 1.)], hi)
            }
            let mag = a.bounded(v[i].lo * v[j].lo, v[i].hi * v[j].hi);
            a.product(mag.id, v[i], v[j]);
            let (cos, sin) = a.trig(d, lo, hi);
            a.product(r, mag, cos);
            a.product(s, mag, sin);
        }
        let [ff, ft, tf, tt] = line.y();
        for (k, (g, b), (gm, bm), sign) in [(i, ff, ft, orientation), (j, tt, tf, -orientation)] {
            // Sij = conj(Yii) Wii + conj(Yij) Wij.
            let p = [(w[k], g), (r, gm), (s, bm * sign)];
            let q = [(w[k], -b), (r, -bm), (s, gm * sign)];
            let (rp, rq) = balances[k];
            a.add(rp, &p, 1.);
            a.add(rq, &q, 1.);
            if line.rate > 0. {
                // Normalize the cones so high ratings do not dominate residuals.
                let scale = 1. / line.rate.max(1.);
                let ps = p.map(|(i, x)| (i, x * scale));
                let qs = q.map(|(i, x)| (i, x * scale));
                a.soc(&[(line.rate * scale, &[]), (0., &ps), (0., &qs)])
            }
        }
    }
    let n = a.q.len();
    let h = CscMatrix::new_from_triplets(n, n, diag.clone(), diag, vals);
    let mat = CscMatrix::new_from_triplets(a.rhs.len(), n, a.rows, a.cols, a.values);
    let settings = DefaultSettings {
        verbose: false,
        tol_gap_abs: 1e-10,
        tol_gap_rel: 1e-10,
        tol_feas: 1e-10,
        static_regularization_constant: 1e-10,
        max_step_fraction: 0.95,
        ..Default::default()
    };
    let mut solver = DefaultSolver::new(&h, &a.q, &mat, &a.rhs, &a.cones, settings)
        .map_err(|e| e.to_string())?;
    solver.solve();
    let result = &solver.solution;
    if result.status != SolverStatus::Solved {
        return Err(format!("conic solver: {:?}", result.status));
    }
    let extract = |ids: Vec<usize>| ids.into_iter().map(|id| result.x[id]).collect();
    Solution {
        vm: w.iter().map(|&id| result.x[id].sqrt()).collect(),
        va: extract(theta),
        pg: extract(pg),
        qg: extract(qg),
        cost: result.obj_val_dual * scale + offset,
        lmp_p: balances
            .iter()
            .map(|&(p, _)| result.z[p] * scale / case.base)
            .collect(),
        lmp_q: balances
            .iter()
            .map(|&(_, q)| result.z[q] * scale / case.base)
            .collect(),
        iterations: result.iterations as usize,
    }
    .checked()
}
