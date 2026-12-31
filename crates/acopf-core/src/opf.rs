use super::*;
use std::ops::{Add, Mul, Sub};

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Coordinates {
    Polar,
    Rectangular,
}

// A branch has only four voltage coordinates. Differentiate locally, then
// scatter each block into the global sparse Lagrangian Hessian.
#[derive(Clone, Copy, Default)]
struct Jet {
    v: f64,
    d: [f64; 4],
    h: [[f64; 4]; 4],
}
impl Jet {
    fn var(v: f64, i: usize) -> Self {
        let mut a = Self {
            v,
            ..Self::default()
        };
        a.d[i] = 1.;
        a
    }
    fn map(self, v: f64, first: f64, second: f64) -> Self {
        let mut r = self * first;
        r.v = v;
        for i in 0..4 {
            for j in 0..4 {
                r.h[i][j] += second * self.d[i] * self.d[j]
            }
        }
        r
    }
    fn angle(a: Self, b: Self) -> Self {
        let (x, y) = (a.v, b.v);
        let r = x * x + y * y;
        let mut t = a * (-y / r) + b * (x / r);
        t.v = y.atan2(x);
        for i in 0..4 {
            for j in 0..4 {
                t.h[i][j] += (2. * x * y * (a.d[i] * a.d[j] - b.d[i] * b.d[j])
                    + (y * y - x * x) * (a.d[i] * b.d[j] + b.d[i] * a.d[j]))
                    / (r * r);
            }
        }
        t
    }
}
impl Add for Jet {
    type Output = Self;
    fn add(mut self, b: Self) -> Self {
        self.v += b.v;
        for i in 0..4 {
            self.d[i] += b.d[i];
            for j in 0..4 {
                self.h[i][j] += b.h[i][j]
            }
        }
        self
    }
}
impl Mul<f64> for Jet {
    type Output = Self;
    fn mul(mut self, b: f64) -> Self {
        self.v *= b;
        for i in 0..4 {
            self.d[i] *= b;
            for j in 0..4 {
                self.h[i][j] *= b
            }
        }
        self
    }
}
impl Sub for Jet {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        self + b * (-1.)
    }
}
impl Mul for Jet {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let mut r = self * b.v + b * self.v;
        r.v = self.v * b.v;
        for i in 0..4 {
            for j in 0..4 {
                r.h[i][j] += self.d[i] * b.d[j] + b.d[i] * self.d[j]
            }
        }
        r
    }
}

type Entry = (usize, usize, f64);
#[derive(Default)]
struct Model {
    eq: Vec<f64>,
    ineq: Vec<f64>,
    je: Vec<Entry>,
    ji: Vec<Entry>,
    h: Vec<Entry>,
    grad: Vec<f64>,
}
impl Model {
    fn term(&mut self, idx: &[usize], a: Jet, row: usize, dual: &[f64], eq: bool) {
        let (values, jac) = if eq {
            (&mut self.eq, &mut self.je)
        } else {
            (&mut self.ineq, &mut self.ji)
        };
        values[row] += a.v;
        let weight = dual.get(row).copied().unwrap_or_default();
        for (i, &k) in idx.iter().enumerate() {
            jac.push((row, k, a.d[i]));
            for (j, &l) in idx.iter().enumerate() {
                self.h.push((k, l, a.h[i][j] * weight))
            }
        }
    }
    fn bounds(&mut self, idx: &[usize], a: Jet, lo: f64, hi: f64, y: &[f64], z: &[f64]) {
        if lo == hi {
            let k = self.eq.len();
            self.eq.push(-lo);
            self.term(idx, a, k, y, true);
        } else {
            for (sign, b) in [(-1., lo), (1., hi)] {
                if b.is_finite() {
                    let k = self.ineq.len();
                    self.ineq.push(-sign * b);
                    self.term(idx, a * sign, k, z, false);
                }
            }
        }
    }
    fn update(&mut self, case: &Case, coord: Coordinates, x: &[f64], y: &[f64], z: &[f64]) {
        let n = case.buses.len();
        self.eq.clear();
        self.eq.resize(2 * n, 0.);
        self.ineq.clear();
        self.je.clear();
        self.ji.clear();
        self.h.clear();
        self.grad.fill(0.);
        let polar = coord == Coordinates::Polar;
        for (i, b) in case.buses.iter().enumerate() {
            let idx = [2 * i, 2 * i + 1];
            let (a, d) = (Jet::var(x[idx[0]], 0), Jet::var(x[idx[1]], 1));
            let w = if polar { a * a } else { a * a + d * d };
            self.eq[i] = b.pd;
            self.eq[n + i] = b.qd;
            self.term(&idx, w * b.gs, i, y, true);
            self.term(&idx, w * (-b.bs), n + i, y, true);
            self.bounds(&idx, w, b.vmin * b.vmin, b.vmax * b.vmax, y, z);
            if b.kind == Kind::Slack {
                if polar {
                    self.bounds(&idx, d, b.va, b.va, y, z);
                } else {
                    let (sin, cos) = b.va.sin_cos();
                    self.bounds(&idx, d * cos - a * sin, 0., 0., y, z);
                    self.bounds(&idx, a * cos + d * sin, 0., f64::INFINITY, y, z);
                }
            }
        }
        for (i, g) in case.gens.iter().enumerate() {
            let k = 2 * (n + i);
            for (j, lo, hi, row) in [
                (k, g.pmin, g.pmax, g.bus),
                (k + 1, g.qmin, g.qmax, g.bus + n),
            ] {
                self.eq[row] -= x[j];
                self.je.push((row, j, -1.));
                self.bounds(&[j], Jet::var(x[j], 0), lo, hi, y, z);
            }
            self.grad[k] = (2. * g.c2 * x[k] + g.c1) / SCALE;
            self.h.push((k, k, 2. * g.c2 / SCALE));
        }
        for l in &case.branches {
            let (i, j) = (l.f, l.t);
            let idx = [2 * i, 2 * i + 1, 2 * j, 2 * j + 1];
            let [a, b, c, d] = std::array::from_fn(|k| Jet::var(x[idx[k]], k));
            let (u, v, r, s) = if polar {
                let t = b - d;
                let (sn, cs) = t.v.sin_cos();
                (
                    a * a,
                    c * c,
                    a * c * t.map(cs, -sn, -cs),
                    a * c * t.map(sn, cs, -sn),
                )
            } else {
                (a * a + b * b, c * c + d * d, a * c + b * d, b * c - a * d)
            };
            let [ff, ft, tf, tt] = l.y();
            for (bus, w, im, diag, off) in [(i, u, s, ff, ft), (j, v, s * (-1.), tt, tf)] {
                let p = w * diag.0 + r * off.0 + im * off.1;
                let q = w * (-diag.1) + im * off.0 - r * off.1;
                self.term(&idx, p, bus, y, true);
                self.term(&idx, q, n + bus, y, true);
                if l.rate > 0. {
                    self.bounds(
                        &idx,
                        p * p + q * q,
                        f64::NEG_INFINITY,
                        l.rate * l.rate,
                        y,
                        z,
                    )
                }
            }
            if l.amin > -std::f64::consts::TAU || l.amax < std::f64::consts::TAU {
                let angle = if polar { b - d } else { Jet::angle(r, s) };
                let lo = if l.amin <= -std::f64::consts::TAU {
                    f64::NEG_INFINITY
                } else {
                    l.amin
                };
                let hi = if l.amax >= std::f64::consts::TAU {
                    f64::INFINITY
                } else {
                    l.amax
                };
                self.bounds(&idx, angle, lo, hi, y, z);
            }
        }
    }
}
const SCALE: f64 = 1000.;
fn norm(x: &[f64]) -> f64 {
    x.iter().fold(0_f64, |m, v| {
        if v.is_finite() {
            m.max(v.abs())
        } else {
            f64::INFINITY
        }
    })
}
fn step(x: &[f64], dx: &[f64], tau: f64) -> f64 {
    x.iter()
        .zip(dx)
        .filter(|(_, d)| **d < 0.)
        .fold(1_f64, |a, (v, d)| a.min(-tau * v / d))
}
fn advance(x: &mut [f64], d: &[f64], step: f64) {
    for (v, d) in x.iter_mut().zip(d) {
        *v += step * d
    }
}

/// Infeasible-start Mehrotra predictor-corrector. Equalities use
/// network injection + demand - generation, so the price sign is positive.
pub fn opf(case: &Case, coord: Coordinates) -> Result<Solution, String> {
    case.validate()?;
    let n = case.buses.len();
    let mut x = Vec::new();
    for b in &case.buses {
        let v = b.vm.clamp(b.vmin, b.vmax);
        x.extend(if coord == Coordinates::Polar {
            [v, b.va]
        } else {
            [v * b.va.cos(), v * b.va.sin()]
        });
    }
    for g in &case.gens {
        x.extend([g.p.clamp(g.pmin, g.pmax), g.q.clamp(g.qmin, g.qmax)])
    }
    let nx = x.len();
    let mut m = Model {
        grad: vec![0.; nx],
        ..Model::default()
    };
    m.update(case, coord, &x, &[], &[]);
    let mut y = vec![0.; m.eq.len()];
    let mut s: Vec<_> = m.ineq.iter().map(|v| (-v).max(0.1)).collect();
    let mut z: Vec<_> = s.iter().map(|v| 0.1 / v).collect();
    let mut ds = vec![0.; s.len()];
    let mut dz = ds.clone();
    let nz = nx + y.len();
    let mut rhs = vec![0.; nz + s.len()];
    let mut original = rhs.clone();
    let mut error = rhs.clone();
    let mut scale = rhs.clone();
    let mut lu: Option<Lu> = None;
    for iter in 0..120 {
        m.update(case, coord, &x, &y, &z);
        for &(i, k, v) in &m.je {
            m.grad[k] += v * y[i];
            m.h.extend([(nx + i, k, v), (k, nx + i, v)]);
        }
        for (i, h) in m.ineq.iter_mut().enumerate() {
            *h += s[i]
        }
        // Keep inequality multipliers in the saddle system. Eliminating
        // them would form J' diag(z/s) J, ill-conditioned at active limits.
        for &(i, k, v) in &m.ji {
            m.grad[k] += v * z[i];
            m.h.extend([(nz + i, k, v), (k, nz + i, v)]);
        }
        for i in 0..s.len() {
            m.h.push((nz + i, nz + i, -s[i] / z[i]))
        }
        let mu = s.iter().zip(&z).map(|(a, b)| a * b).sum::<f64>() / s.len().max(1) as f64;
        let residual = norm(&m.eq).max(norm(&m.ineq)).max(norm(&m.grad));
        if !residual.is_finite() || !mu.is_finite() {
            return Err("nonfinite KKT residual".into());
        }
        if residual < 1e-8 && mu < 1e-10 {
            let mut vm = Vec::new();
            let mut va = Vec::new();
            for v in x[..2 * n].as_chunks::<2>().0 {
                let (a, b) = if coord == Coordinates::Polar {
                    (v[0], v[1])
                } else {
                    (v[0].hypot(v[1]), v[1].atan2(v[0]))
                };
                vm.push(a);
                va.push(b)
            }
            let pg: Vec<_> = x[2 * n..].iter().step_by(2).copied().collect();
            let qg = x[2 * n + 1..].iter().step_by(2).copied().collect();
            let cost = case
                .gens
                .iter()
                .zip(&pg)
                .map(|(g, p)| (g.c2 * p + g.c1) * p + g.c0)
                .sum();
            let price = |v: &[f64]| v.iter().map(|a| a * SCALE / case.base).collect();
            return Solution {
                vm,
                va,
                pg,
                qg,
                cost,
                lmp_p: price(&y[..n]),
                lmp_q: price(&y[n..2 * n]),
                iterations: iter,
            }
            .checked();
        }
        if let Some(f) = &mut lu {
            f.refactor(&m.h)?
        } else {
            lu = Some(Lu::new(rhs.len(), &m.h)?)
        }
        let mut target = 0.;
        for correct in [false, true] {
            for (b, g) in rhs.iter_mut().zip(m.grad.iter().chain(&m.eq)) {
                *b = -g
            }
            for i in 0..s.len() {
                let cross = if correct { ds[i] * dz[i] } else { 0. };
                rhs[nz + i] = (cross - target) / z[i] - m.ineq[i] + s[i];
                ds[i] = -m.ineq[i];
            }
            let factor = lu.as_mut().unwrap();
            original.copy_from_slice(&rhs);
            factor.solve(&mut rhs)?;
            for pass in 0..=3 {
                error.copy_from_slice(&original);
                if pass == 3 {
                    for (s, b) in scale.iter_mut().zip(&original) {
                        *s = 1. + b.abs();
                    }
                }
                for &(i, j, v) in &m.h {
                    let product = v * rhs[j];
                    error[i] -= product;
                    if pass == 3 {
                        scale[i] += product.abs();
                    }
                }
                if pass == 3 {
                    if error
                        .iter()
                        .zip(&scale)
                        .any(|(e, s)| !e.is_finite() || !s.is_finite() || e.abs() > 1e-10 * s)
                    {
                        return Err("KKT refinement failed backward error check".into());
                    }
                    break;
                }
                if norm(&error) < 1e-12 {
                    break;
                }
                if pass == 1 {
                    factor.update(&m.h, true)?;
                    rhs.copy_from_slice(&original);
                    factor.solve(&mut rhs)?;
                } else {
                    factor.solve(&mut error)?;
                    advance(&mut rhs, &error, 1.);
                }
            }
            dz.copy_from_slice(&rhs[nz..]);
            for &(i, k, v) in &m.ji {
                ds[i] -= v * rhs[k]
            }
            let tau = if correct { 0.9995 } else { 1. };
            let (mut ap, ad) = (step(&s, &ds, tau), step(&z, &dz, tau));
            if coord == Coordinates::Polar {
                for k in (0..2 * n).step_by(2) {
                    if rhs[k] < 0. {
                        ap = ap.min(-tau * x[k] / rhs[k]);
                    }
                }
            }
            if correct {
                advance(&mut x, &rhs[..nx], ap);
                advance(&mut s, &ds, ap);
                advance(&mut y, &rhs[nx..], ad);
                advance(&mut z, &dz, ad);
            } else if mu > 0. {
                let affine = (0..s.len())
                    .map(|i| (s[i] + ap * ds[i]) * (z[i] + ad * dz[i]))
                    .sum::<f64>()
                    / s.len() as f64;
                target = mu * (affine / mu).clamp(0., 1.).powi(3);
            }
        }
    }
    Err("OPF iteration limit".into())
}
