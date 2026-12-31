//! Sparse polar AC power flow. Branch and bus indices are zero-based.
use crate::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Method {
    Newton,
    /// Fast decoupled, series resistance omitted in the angle step.
    Xb,
    /// Fast decoupled, series resistance omitted in the magnitude step.
    Bx,
}

/// Discrete tap controller. `step` is the signed ratio change for low
/// voltage (usually negative on the secondary). `deadband` is a half-width.
#[derive(Clone, Copy, Debug)]
pub struct Oltc {
    pub branch: usize,
    pub bus: usize,
    pub target: f64,
    pub deadband: f64,
    pub min: f64,
    pub max: f64,
    pub step: f64,
}

const TOL: f64 = 1e-9;
type Entry = (usize, usize, f64);
type Edge = (usize, usize, [(f64, f64); 2]);

struct State {
    vm: Vec<f64>,
    va: Vec<f64>,
    p: Vec<f64>,
    q: Vec<f64>,
    pg: Vec<f64>,
    qg: Vec<f64>,
    kind: Vec<Kind>,
    iterations: usize,
}

// Each directional term is kept separate, including parallel transformers.
/// Preassembled network for repeated injection evaluations at fixed taps.
pub struct Network {
    diag: Vec<(f64, f64)>,
    edges: Vec<Edge>,
}

impl Network {
    /// Input buses and branch endpoints must be valid.
    pub fn build(case: &Case) -> Self {
        let mut diag: Vec<_> = case.buses.iter().map(|b| (b.gs, b.bs)).collect();
        let mut edges = Vec::with_capacity(case.branches.len());
        for e in &case.branches {
            let [ff, ft, tf, tt] = e.y();
            diag[e.f].0 += ff.0;
            diag[e.f].1 += ff.1;
            diag[e.t].0 += tt.0;
            diag[e.t].1 += tt.1;
            edges.push((e.f, e.t, [ft, tf]));
        }
        Self { diag, edges }
    }
    /// Overwrite (P,Q) in bus order. Scratch stores the rectangular voltages.
    pub fn injections(
        &self,
        vm: &[f64],
        va: &[f64],
        scratch: &mut [[f64; 2]],
        out: &mut [[f64; 2]],
    ) {
        let n = self.diag.len();
        assert!(vm.len() == n && va.len() == n && scratch.len() == n && out.len() == n);
        for i in 0..n {
            let (s, c) = va[i].sin_cos();
            let v = vm[i];
            scratch[i] = [v * c, v * s];
            let (g, b) = self.diag[i];
            out[i] = [v * v * g, -v * v * b];
        }
        for &(i, j, [(g, b), (h, d)]) in &self.edges {
            let [x, y] = scratch[i];
            let [u, v] = scratch[j];
            let r = x.mul_add(u, y * v);
            let t = y.mul_add(u, -x * v);
            out[i][0] = g.mul_add(r, b.mul_add(t, out[i][0]));
            out[i][1] = g.mul_add(t, (-b).mul_add(r, out[i][1]));
            out[j][0] = h.mul_add(r, (-d).mul_add(t, out[j][0]));
            out[j][1] = (-h).mul_add(t, (-d).mul_add(r, out[j][1]));
        }
    }
}

struct Layout {
    a: Vec<usize>,
    m: Vec<usize>,
    na: usize,
    nm: usize,
}
const FIXED: usize = usize::MAX;
impl Layout {
    fn new(kind: &[Kind]) -> Self {
        let mut na = 0;
        let mut nm = 0;
        let mut a = vec![FIXED; kind.len()];
        let mut m = a.clone();
        for (i, &k) in kind.iter().enumerate() {
            if k != Kind::Slack {
                a[i] = na;
                na += 1;
            }
            if k == Kind::Pq {
                m[i] = nm;
                nm += 1;
            }
        }
        Self { a, m, na, nm }
    }

    // B' omits charging, shunts and tap magnitudes. B'' omits phase shifts.
    fn factor(&self, case: &Case, method: Method, angle: bool) -> Result<Option<Lu>, String> {
        let (index, n) = if angle {
            (&self.a, self.na)
        } else {
            (&self.m, self.nm)
        };
        if n == 0 {
            return Ok(None);
        }
        let mut entries = Vec::with_capacity(n + 4 * case.branches.len());
        if !angle {
            for (&i, b) in index.iter().zip(&case.buses) {
                if i != FIXED {
                    entries.push((i, i, -b.bs));
                }
            }
        }
        for branch in &case.branches {
            let mut e = branch.clone();
            if angle {
                e.b = 0.;
                e.tap = 1.;
            } else {
                e.shift = 0.;
            }
            if angle == (method == Method::Xb) {
                if e.x == 0. {
                    return Err("fast decoupled flow requires nonzero series reactance".into());
                }
                e.r = 0.;
            }
            let f = index[e.f];
            let t = index[e.t];
            for ((i, j), (_, b)) in [(f, f), (f, t), (t, f), (t, t)].into_iter().zip(e.y()) {
                if i != FIXED && j != FIXED {
                    entries.push((i, j, -b));
                }
            }
        }
        Lu::new(n, &entries).map(Some)
    }
}

impl State {
    fn evaluate(&mut self, net: &Network, l: &Layout, mut jac: Option<&mut Vec<Entry>>) {
        for (i, &(g, b)) in net.diag.iter().enumerate() {
            let v2 = self.vm[i] * self.vm[i];
            self.p[i] = v2 * g;
            self.q[i] = -v2 * b;
        }
        for &(i, j, [ft, tf]) in &net.edges {
            let (s, c) = (self.va[i] - self.va[j]).sin_cos();
            let v = self.vm[i] * self.vm[j];
            for (i, j, (g, b), s) in [(i, j, ft, s), (j, i, tf, -s)] {
                let p = v * (g * c + b * s);
                let q = v * (g * s - b * c);
                self.p[i] += p;
                self.q[i] += q;
                if let Some(ref mut a) = jac {
                    if l.a[i] != FIXED && l.a[j] != FIXED {
                        a.push((l.a[i], l.a[j], q));
                        if l.m[j] != FIXED {
                            a.push((l.a[i], l.na + l.m[j], p / self.vm[j]));
                        }
                        if l.m[i] != FIXED {
                            a.push((l.na + l.m[i], l.a[j], -p));
                            if l.m[j] != FIXED {
                                a.push((l.na + l.m[i], l.na + l.m[j], q / self.vm[j]));
                            }
                        }
                    }
                }
            }
        }
        if let Some(a) = jac {
            for (i, &(g, b)) in net.diag.iter().enumerate() {
                let h = l.a[i];
                if h == FIXED {
                    continue;
                }
                let v = self.vm[i];
                let p = self.p[i];
                let q = self.q[i];
                a.push((h, h, -q - b * v * v));
                if l.m[i] != FIXED {
                    let k = l.na + l.m[i];
                    a.push((h, k, p / v + g * v));
                    a.push((k, h, p - g * v * v));
                    a.push((k, k, q / v - b * v));
                }
            }
        }
    }

    fn solve(&mut self, case: &Case, method: Method, net: &Network) -> Result<(), String> {
        let l = Layout::new(&self.kind);
        let mut ps: Vec<_> = case.buses.iter().map(|b| -b.pd).collect();
        let mut qs: Vec<_> = case.buses.iter().map(|b| -b.qd).collect();
        for (k, g) in case.gens.iter().enumerate() {
            ps[g.bus] += self.pg[k];
            qs[g.bus] += self.qg[k];
        }
        let n = l.na + l.nm;
        let mut rhs = vec![0.; n];
        let nr = method == Method::Newton;
        let mut jac = Vec::with_capacity(if nr {
            4 * (net.diag.len() + 2 * net.edges.len())
        } else {
            0
        });
        let (bp, bq) = if nr {
            (None, None)
        } else {
            (
                l.factor(case, method, true)?,
                l.factor(case, method, false)?,
            )
        };
        let mut factor: Option<Lu> = None;
        let mut before = vec![[0.; 2]; if nr { ps.len() } else { 0 }];
        for _ in 0..100 {
            jac.clear();
            self.evaluate(net, &l, nr.then_some(&mut jac));
            for i in 0..ps.len() {
                if l.a[i] != FIXED {
                    rhs[l.a[i]] = ps[i] - self.p[i];
                }
                if l.m[i] != FIXED {
                    rhs[l.na + l.m[i]] = qs[i] - self.q[i];
                }
            }
            if rhs.iter().all(|v| v.abs() <= TOL) {
                return Ok(());
            }
            if rhs.iter().any(|v| !v.is_finite()) {
                return Err("nonfinite power mismatch".into());
            }
            self.iterations += 1;
            if nr {
                let initial = rhs.iter().map(|v| v.abs()).fold(0., f64::max);
                if let Some(lu) = &mut factor {
                    lu.refactor(&jac)?;
                } else {
                    factor = Some(Lu::new(n, &jac)?);
                }
                factor.as_ref().unwrap().solve(&mut rhs)?;
                for (i, v) in before.iter_mut().enumerate() {
                    *v = [self.vm[i], self.va[i]];
                }
                let mut alpha = 1.;
                loop {
                    for (i, &[vm, va]) in before.iter().enumerate() {
                        if l.a[i] != FIXED {
                            self.va[i] = va + alpha * rhs[l.a[i]];
                        }
                        if l.m[i] != FIXED {
                            self.vm[i] = vm + alpha * rhs[l.na + l.m[i]];
                        }
                    }
                    if self.vm.iter().all(|v| *v > 0. && v.is_finite()) {
                        self.evaluate(net, &l, None);
                        let bound = initial * (1. - 1e-4 * alpha);
                        if (0..ps.len()).all(|i| {
                            (l.a[i] == FIXED || (ps[i] - self.p[i]).abs() <= bound)
                                && (l.m[i] == FIXED || (qs[i] - self.q[i]).abs() <= bound)
                        }) {
                            break;
                        }
                    }
                    alpha *= 0.5;
                    if alpha < 1e-8 {
                        return Err(format!("Newton line search stalled at {initial:e} pu"));
                    }
                }
                continue;
            } else if let Some(bp) = &bp {
                for (i, &h) in l.a.iter().enumerate() {
                    if h != FIXED {
                        rhs[h] /= self.vm[i];
                    }
                }
                bp.solve(&mut rhs[..l.na])?;
            }
            for (i, &h) in l.a.iter().enumerate() {
                if h != FIXED {
                    self.va[i] += rhs[h];
                }
            }
            if let Some(bq) = &bq {
                self.evaluate(net, &l, None);
                for (i, &k) in l.m.iter().enumerate() {
                    if k != FIXED {
                        rhs[l.na + k] = (qs[i] - self.q[i]) / self.vm[i];
                    }
                }
                bq.solve(&mut rhs[l.na..])?;
            }
            for (i, &k) in l.m.iter().enumerate() {
                if k != FIXED {
                    self.vm[i] += rhs[l.na + k];
                    if self.vm[i] <= 0. || !self.vm[i].is_finite() {
                        return Err("power flow diverged: invalid voltage".into());
                    }
                }
            }
        }
        Err("power flow did not converge in 100 iterations".into())
    }
}

impl State {
    fn dispatch(
        &mut self,
        case: &Case,
        method: Method,
        units: &[Vec<usize>],
        reference: usize,
    ) -> Result<(), String> {
        for (i, b) in case.buses.iter().enumerate() {
            self.kind[i] = b.kind;
            if b.kind != Kind::Pq {
                self.vm[i] = b.vm;
            }
        }
        for (k, g) in case.gens.iter().enumerate() {
            self.pg[k] = g.p;
            self.qg[k] = g.q.clamp(g.qmin, g.qmax);
        }
        let net = Network::build(case);
        let mut slack = reference;
        loop {
            self.solve(case, method, &net)?;
            let first = units[slack][0];
            self.pg[first] = self.p[slack] + case.buses[slack].pd
                - units[slack][1..].iter().map(|&k| self.pg[k]).sum::<f64>();
            let mut changed = false;
            let mut slack_limited = false;
            for (i, group) in units.iter().enumerate() {
                if self.kind[i] == Kind::Pq {
                    continue;
                }
                let mut lo = 0.;
                let mut hi = 0.;
                for &k in group {
                    lo += case.gens[k].qmin;
                    hi += case.gens[k].qmax;
                }
                let q = self.q[i] + case.buses[i].qd;
                if !q.is_finite() {
                    return Err("nonfinite reactive dispatch".into());
                }
                let share = if hi > lo {
                    ((q - lo) / (hi - lo)).clamp(0., 1.)
                } else {
                    0.
                };
                for &k in group {
                    let g = &case.gens[k];
                    self.qg[k] = g.qmin + share * (g.qmax - g.qmin);
                }
                if q < lo - TOL || q > hi + TOL {
                    if i == slack {
                        slack_limited = true;
                    } else {
                        self.kind[i] = Kind::Pq;
                        changed = true;
                    }
                }
            }
            if changed {
                continue;
            }
            if !slack_limited {
                break;
            }
            self.kind[slack] = Kind::Pq;
            slack = self
                .kind
                .iter()
                .position(|&k| k == Kind::Pv)
                .ok_or("reactive limits exhausted all voltage regulators")?;
            self.kind[slack] = Kind::Slack;
        }
        let offset = case.buses[reference].va - self.va[reference];
        for a in &mut self.va {
            *a += offset;
        }
        Ok(())
    }
}

/// Solve AC power flow with generator reactive limits and discrete tap control.
/// Generator active setpoints are fixed except for slack balancing.
pub fn power_flow(case: &Case, method: Method, controls: &[Oltc]) -> Result<Solution, String> {
    power_flow_with_taps(case, method, controls).map(|(s, _)| s)
}

/// As [`power_flow`], also returning the final tap ratio of every branch.
/// At a mechanical stop the controller can remain outside its deadband.
pub fn power_flow_with_taps(
    case: &Case,
    method: Method,
    controls: &[Oltc],
) -> Result<(Solution, Vec<f64>), String> {
    let n = case.buses.len();
    case.validate()?;
    let mut units = vec![Vec::new(); n];
    for (k, g) in case.gens.iter().enumerate() {
        if g.bus >= n || !g.qmin.is_finite() || !g.qmax.is_finite() || g.qmin > g.qmax {
            return Err("invalid generator bus or reactive limits".into());
        }
        units[g.bus].push(k);
    }
    let mut reference = None;
    for (i, b) in case.buses.iter().enumerate() {
        if b.kind == Kind::Slack && reference.replace(i).is_some() {
            return Err("power flow requires one slack bus".into());
        }
        if b.kind != Kind::Pq && units[i].is_empty() {
            return Err(format!("missing generator at regulated bus {}", b.id));
        }
        if b.vm <= 0. || !b.vm.is_finite() || !b.va.is_finite() {
            return Err("invalid initial voltage".into());
        }
    }
    let reference = reference.ok_or("missing slack bus")?;
    if case
        .branches
        .iter()
        .any(|e| e.f >= n || e.t >= n || e.f == e.t)
    {
        return Err("invalid branch endpoints".into());
    }
    for (k, c) in controls.iter().enumerate() {
        if c.branch >= case.branches.len()
            || c.bus >= n
            || controls[..k].iter().any(|other| other.branch == c.branch)
            || !(c.min > 0.
                && c.min <= case.branches[c.branch].tap
                && case.branches[c.branch].tap <= c.max
                && c.max.is_finite()
                && c.target > 0.
                && c.target.is_finite()
                && c.deadband >= 0.
                && c.deadband.is_finite()
                && c.step.is_finite()
                && c.step != 0.)
        {
            return Err("invalid or duplicate tap controller".into());
        }
    }
    let mut state = State {
        vm: case.buses.iter().map(|b| b.vm).collect(),
        va: case.buses.iter().map(|b| b.va).collect(),
        p: vec![0.; n],
        q: vec![0.; n],
        pg: vec![0.; case.gens.len()],
        qg: vec![0.; case.gens.len()],
        kind: vec![Kind::Pq; n],
        iterations: 0,
    };
    let mut adjusted = (!controls.is_empty()).then(|| case.clone());
    let mut moves = 0;
    loop {
        state.dispatch(adjusted.as_ref().unwrap_or(case), method, &units, reference)?;
        let Some(network) = &mut adjusted else {
            break;
        };
        let mut changed = false;
        for c in controls {
            let error = c.target - state.vm[c.bus];
            if error.abs() <= c.deadband {
                continue;
            }
            let tap = &mut network.branches[c.branch].tap;
            let next = *tap + error.signum() * c.step;
            if next < c.min - 1e-12 || next > c.max + 1e-12 {
                continue;
            }
            *tap = next.clamp(c.min, c.max);
            changed = true;
        }
        if !changed {
            break;
        }
        moves += 1;
        if moves > 100 {
            return Err("tap controllers failed to settle after 100 rounds".into());
        }
    }
    let taps = adjusted
        .as_ref()
        .unwrap_or(case)
        .branches
        .iter()
        .map(|e| e.tap)
        .collect();
    let cost = case
        .gens
        .iter()
        .zip(&state.pg)
        .map(|(g, &p)| (g.c2 * p + g.c1) * p + g.c0)
        .sum();
    Ok((
        Solution {
            vm: state.vm,
            va: state.va,
            pg: state.pg,
            qg: state.qg,
            cost,
            lmp_p: Vec::new(),
            lmp_q: Vec::new(),
            iterations: state.iterations,
        }
        .checked()?,
        taps,
    ))
}

/// Prepared chronological XB/BX power flow. Each new trace starts at the case
/// voltages. Reuse the sparse factors until a reactive limit requires switching.
pub struct ProfileFlow<'a> {
    case: &'a Case,
    method: Method,
    net: Network,
    bp: Option<Lu>,
    bq: Option<Lu>,
    angle: Vec<usize>,
    magnitude: Vec<usize>,
    p: Vec<f64>,
    q: Vec<f64>,
    limits: Vec<(usize, f64, f64)>,
    vm: Vec<f64>,
    va: Vec<f64>,
    coupling: Vec<[f64; 4]>,
    active: Vec<f64>,
    reactive: Vec<f64>,
    rhs: Vec<f64>,
}

impl<'a> ProfileFlow<'a> {
    pub fn new(case: &'a Case, method: Method) -> Result<Self, String> {
        case.validate()?;
        if method == Method::Newton {
            return Err("profile flow requires XB or BX".into());
        }
        let n = case.buses.len();
        let kind: Vec<_> = case.buses.iter().map(|b| b.kind).collect();
        let layout = Layout::new(&kind);
        let mut p: Vec<_> = case.buses.iter().map(|b| -b.pd).collect();
        let mut q = vec![0.; n];
        let mut bounds = vec![None; n];
        for g in &case.gens {
            p[g.bus] += g.p;
            q[g.bus] += g.q.clamp(g.qmin, g.qmax);
            let (lo, hi) = bounds[g.bus].get_or_insert((0., 0.));
            *lo += g.qmin;
            *hi += g.qmax;
        }
        let mut limits = Vec::new();
        for (i, b) in case.buses.iter().enumerate() {
            if b.kind != Kind::Pq {
                let (lo, hi) = bounds[i].ok_or_else(|| format!("no regulator at bus {}", b.id))?;
                limits.push((i, lo, hi));
            }
        }
        Ok(Self {
            case,
            method,
            net: Network::build(case),
            bp: layout.factor(case, method, true)?,
            bq: layout.factor(case, method, false)?,
            angle: (0..n).filter(|&i| kind[i] != Kind::Slack).collect(),
            magnitude: (0..n).filter(|&i| kind[i] == Kind::Pq).collect(),
            p,
            q,
            limits,
            vm: vec![0.; n],
            va: vec![0.; n],
            coupling: vec![[0.; 4]; case.branches.len()],
            active: vec![0.; n],
            reactive: vec![0.; n],
            rhs: vec![0.; n],
        })
    }

    fn reset(&mut self) {
        for (i, b) in self.case.buses.iter().enumerate() {
            self.vm[i] = b.vm;
            self.va[i] = b.va;
        }
        self.rotate();
        self.evaluate::<false>();
    }

    // The magnitude correction leaves all angle differences unchanged.
    // Cache both directional coefficients while forming the Q right hand side.
    fn rotate(&mut self) {
        for ((v, &(_, b)), out) in self.vm.iter().zip(&self.net.diag).zip(&mut self.reactive) {
            *out = -b * v * v;
        }
        for (&(i, j, [(g, b), (h, d)]), coeff) in self.net.edges.iter().zip(&mut self.coupling) {
            let (s, c) = (self.va[i] - self.va[j]).sin_cos();
            let v = self.vm[i] * self.vm[j];
            *coeff = [
                g.mul_add(c, b * s),
                g.mul_add(s, -b * c),
                h.mul_add(c, -d * s),
                (-h).mul_add(s, -d * c),
            ];
            self.reactive[i] = v.mul_add(coeff[1], self.reactive[i]);
            self.reactive[j] = v.mul_add(coeff[3], self.reactive[j]);
        }
    }

    // Only recheck Q at the corrected magnitude once P has converged.
    fn evaluate<const REACTIVE: bool>(&mut self) {
        let out = if REACTIVE {
            &mut self.reactive
        } else {
            &mut self.active
        };
        for ((v, &(g, b)), value) in self.vm.iter().zip(&self.net.diag).zip(out.iter_mut()) {
            *value = v * v * if REACTIVE { -b } else { g };
        }
        let k = usize::from(REACTIVE);
        for (&(i, j, _), coeff) in self.net.edges.iter().zip(&self.coupling) {
            let v = self.vm[i] * self.vm[j];
            out[i] = v.mul_add(coeff[k], out[i]);
            out[j] = v.mul_add(coeff[k + 2], out[j]);
        }
    }

    /// Scale demand (both P and Q) and active setpoints. Write hour-major
    /// [magnitude in pu, angle in radians] and return the number of switched hours.
    pub fn solve(&mut self, factors: &[f64], out: &mut [[f64; 2]]) -> Result<usize, String> {
        let n = self.vm.len();
        if factors.len().checked_mul(n) != Some(out.len()) {
            return Err("expected one voltage per hour and bus".into());
        }
        self.reset();
        let mut switched = 0;
        for (hour, (&scale, row)) in factors.iter().zip(out.chunks_exact_mut(n)).enumerate() {
            if !scale.is_finite() || scale < 0. {
                return Err(format!("invalid scale at hour {hour}"));
            }
            self.fixed(scale).map_err(|e| format!("hour {hour}: {e}"))?;
            if self.limits.iter().any(|&(i, lo, hi)| {
                let q = self.reactive[i] + self.case.buses[i].qd * scale;
                !(lo - TOL..=hi + TOL).contains(&q)
            }) {
                let mut c = self.case.clone();
                for b in &mut c.buses {
                    b.pd *= scale;
                    b.qd *= scale;
                }
                for g in &mut c.gens {
                    g.p *= scale;
                }
                let s =
                    power_flow(&c, self.method, &[]).map_err(|e| format!("hour {hour}: {e}"))?;
                for (i, v) in row.iter_mut().enumerate() {
                    *v = [s.vm[i], s.va[i]];
                }
                switched += 1;
                self.reset();
            } else {
                for (i, v) in row.iter_mut().enumerate() {
                    *v = [self.vm[i], self.va[i]];
                }
            }
        }
        Ok(switched)
    }

    fn fixed(&mut self, scale: f64) -> Result<(), String> {
        const EPS: f64 = 1e-12;
        let buses = &self.case.buses;
        for _ in 0..100 {
            let mut converged = true;
            for (k, &i) in self.angle.iter().enumerate() {
                let mismatch = self.p[i] * scale - self.active[i];
                converged &= mismatch.abs() <= EPS;
                self.rhs[k] = mismatch / self.vm[i];
            }
            if converged {
                self.evaluate::<true>();
                if self
                    .magnitude
                    .iter()
                    .all(|&i| (self.q[i] - buses[i].qd * scale - self.reactive[i]).abs() <= EPS)
                {
                    return Ok(());
                }
            }
            if let Some(lu) = &self.bp {
                lu.solve(&mut self.rhs[..self.angle.len()])?;
                for (&i, &d) in self.angle.iter().zip(&self.rhs) {
                    self.va[i] += d;
                }
            }
            self.rotate();
            if let Some(lu) = &self.bq {
                for (k, &i) in self.magnitude.iter().enumerate() {
                    self.rhs[k] = (self.q[i] - buses[i].qd * scale - self.reactive[i]) / self.vm[i];
                }
                lu.solve(&mut self.rhs[..self.magnitude.len()])?;
                for (&i, &d) in self.magnitude.iter().zip(&self.rhs) {
                    self.vm[i] += d;
                    if self.vm[i] <= 0. || !self.vm[i].is_finite() {
                        return Err("invalid voltage".into());
                    }
                }
            }
            self.evaluate::<false>();
        }
        Err("profile power flow did not converge".into())
    }
}
