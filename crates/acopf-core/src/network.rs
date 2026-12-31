use super::*;
use std::collections::HashMap;

impl Branch {
    /// Complex pi-model admittance blocks in ff, ft, tf, tt order.
    pub fn y(&self) -> [(f64, f64); 4] {
        let d = self.r * self.r + self.x * self.x;
        let (g, b) = (self.r / d, -self.x / d);
        let (s, c) = self.shift.sin_cos();
        let a = self.tap;
        [
            (g / (a * a), (b + self.b / 2.) / (a * a)),
            ((-g * c + b * s) / a, (-b * c - g * s) / a),
            ((-g * c - b * s) / a, (-b * c + g * s) / a),
            (g, b + self.b / 2.),
        ]
    }
}
impl Case {
    pub fn injections(&self, vm: &[f64], va: &[f64], p: &mut [f64], q: &mut [f64]) {
        for (i, b) in self.buses.iter().enumerate() {
            p[i] = b.gs * vm[i] * vm[i];
            q[i] = -b.bs * vm[i] * vm[i];
        }
        for l in &self.branches {
            let (i, j) = (l.f, l.t);
            let (s, h) = (va[i] - va[j] - l.shift).sin_cos();
            let (u, v) = (vm[i] / l.tap, vm[j]);
            let (c, s) = (u * v * h, u * v * s);
            let z = l.r * l.r + l.x * l.x;
            let (g, b) = (l.r / z, -l.x / z);
            let sh = b + l.b / 2.;
            p[i] += g * (u * u - c) - b * s;
            q[i] += -sh * u * u + b * c - g * s;
            p[j] += g * (v * v - c) + b * s;
            q[j] += -sh * v * v + b * c + g * s;
        }
    }

    /// Literal MATPOWER v2 matrices. Never execute MATLAB input.
    pub fn parse(src: &str) -> Result<Self, String> {
        let clean = src
            .lines()
            .map(|l| l.split('%').next().unwrap())
            .collect::<Vec<_>>()
            .join("\n");
        let mut fields = HashMap::new();
        let mut tail = clean.as_str();
        while let Some((line, rest)) = tail
            .split_once('\n')
            .or_else(|| (!tail.is_empty()).then_some((tail, "")))
        {
            if let Some((name, _)) = line
                .trim_start()
                .strip_prefix("mpc.")
                .and_then(|l| l.split_once('='))
            {
                if name.contains(['(', '{']) {
                    return Err(format!("indexed MATPOWER assignment to {name}"));
                }
                let value = tail.split_once('=').unwrap().1.trim_start();
                if fields.insert(name.trim(), value).is_some() {
                    return Err(format!("repeated assignment to {name}"));
                }
            }
            tail = rest;
        }
        let field = |name: &str| {
            fields
                .get(name)
                .copied()
                .ok_or_else(|| format!("missing {name}"))
        };
        if field("version")?
            .split(';')
            .next()
            .unwrap_or_default()
            .trim()
            != "'2'"
        {
            return Err("expected MATPOWER version 2".into());
        }
        let number = |v: &str| {
            v.trim()
                .parse::<f64>()
                .ok()
                .filter(|v| v.is_finite())
                .ok_or_else(|| format!("invalid number {v}"))
        };
        let base = number(
            field("baseMVA")?
                .lines()
                .next()
                .unwrap_or_default()
                .trim()
                .trim_end_matches(';'),
        )?;
        if base <= 0. {
            return Err("invalid baseMVA".into());
        }
        let rows = |name: &str, min: usize| -> Result<Vec<Vec<f64>>, String> {
            let tail = field(name)?;
            let (data, suffix) = tail
                .trim_start()
                .strip_prefix('[')
                .and_then(|v| v.split_once(']'))
                .ok_or_else(|| format!("invalid {name}"))?;
            if !matches!(suffix.lines().next().unwrap_or_default().trim(), "" | ";") {
                return Err(format!("unsupported expression after {name}"));
            }
            data.split([';', '\n'])
                .filter(|l| !l.trim().is_empty())
                .map(|l| {
                    let row = l
                        .split(|c: char| c == ',' || c.is_whitespace())
                        .filter(|v| !v.is_empty())
                        .map(number)
                        .collect::<Result<Vec<_>, _>>()?;
                    if row.len() < min {
                        Err(format!("short {name} row"))
                    } else {
                        Ok(row)
                    }
                })
                .collect()
        };
        let mut buses = Vec::new();
        let mut ids = HashMap::new();
        for r in rows("bus", 13)? {
            let id = r[0] as usize;
            if id == 0 || id as f64 != r[0] || ids.insert(id, buses.len()).is_some() {
                return Err("invalid or duplicate bus id".into());
            }
            let kind = match r[1] {
                1. => Kind::Pq,
                2. => Kind::Pv,
                3. => Kind::Slack,
                _ => return Err("unsupported bus type".into()),
            };
            if r[12] <= 0. || r[11] < r[12] || r[7] <= 0. {
                return Err("invalid voltage".into());
            }
            buses.push(Bus {
                id,
                kind,
                pd: r[2] / base,
                qd: r[3] / base,
                gs: r[4] / base,
                bs: r[5] / base,
                vm: r[7],
                va: r[8].to_radians(),
                vmax: r[11],
                vmin: r[12],
            });
        }
        if buses.iter().filter(|b| b.kind == Kind::Slack).count() != 1 {
            return Err("expected one reference bus".into());
        }
        let index = |v: f64| {
            ids.get(&(v as usize))
                .copied()
                .filter(|_| v.fract() == 0.)
                .ok_or_else(|| format!("unknown bus {v}"))
        };
        let mut gens = Vec::new();
        let mut regulated = vec![false; buses.len()];
        let costs = rows("gencost", 5)?;
        let gr = rows("gen", 10)?;
        if costs.len() != gr.len() {
            return Err("expected one active cost per generator".into());
        }
        for (r, c) in gr.iter().zip(costs) {
            if r[7] <= 0. {
                continue;
            }
            let bus = index(r[0])?;
            if buses[bus].kind != Kind::Pq {
                if regulated[bus] && buses[bus].vm != r[5] {
                    return Err(format!("conflicting setpoints at bus {}", buses[bus].id));
                }
                regulated[bus] = true;
                buses[bus].vm = r[5]
            }
            if r[5] <= 0.
                || r[8] < r[9]
                || r[3] < r[4]
                || c[0] != 2.
                || ![1., 2., 3.].contains(&c[3])
                || c.len() < 4 + c[3] as usize
            {
                return Err("invalid generator or unsupported cost".into());
            }
            let k = 3 + c[3] as usize;
            gens.push(Gen {
                bus,
                p: r[1] / base,
                q: r[2] / base,
                qmax: r[3] / base,
                qmin: r[4] / base,
                pmax: r[8] / base,
                pmin: r[9] / base,
                c0: c[k],
                c1: if k >= 5 { c[k - 1] * base } else { 0. },
                c2: if k == 6 { c[4] * base * base } else { 0. },
            });
        }
        for (bus, online) in buses.iter_mut().zip(regulated) {
            if bus.kind == Kind::Pv && !online {
                bus.kind = Kind::Pq;
            }
        }
        let mut branches = Vec::new();
        for r in rows("branch", 13)? {
            if r[10] <= 0. {
                continue;
            }
            let (f, t) = (index(r[0])?, index(r[1])?);
            if f == t || r[2].hypot(r[3]) == 0. || r[8] < 0. || r[5] < 0. || r[11] > r[12] {
                return Err("invalid branch".into());
            }
            let (amin, amax) = if r[11] == 0. && r[12] == 0. {
                (-360_f64, 360_f64)
            } else {
                (r[11], r[12])
            };
            branches.push(Branch {
                f,
                t,
                r: r[2],
                x: r[3],
                b: r[4],
                rate: r[5] / base,
                tap: if r[8] == 0. { 1. } else { r[8] },
                shift: r[9].to_radians(),
                amin: amin.to_radians(),
                amax: amax.to_radians(),
            });
        }
        if gens.is_empty() {
            return Err("no online generators".into());
        }
        let case = Self {
            base,
            buses,
            gens,
            branches,
        };
        case.validate()?;
        Ok(case)
    }
}

impl Case {
    /// Validate public, editable per-unit inputs before solver assembly.
    pub fn validate(&self) -> Result<(), String> {
        let n = self.buses.len();
        if !self.base.is_finite()
            || self.base <= 0.
            || self.gens.is_empty()
            || self.buses.iter().filter(|b| b.kind == Kind::Slack).count() != 1
        {
            return Err("expected positive base, online generation and one reference".into());
        }
        let mut ids = std::collections::HashSet::with_capacity(n);
        for b in &self.buses {
            if b.id == 0 || !ids.insert(b.id) {
                return Err(format!("invalid or duplicate bus id {}", b.id));
            }
            if ![b.vm, b.va, b.gs, b.bs, b.pd, b.qd, b.vmin, b.vmax]
                .into_iter()
                .all(f64::is_finite)
                || b.vmin <= 0.
                || b.vmin > b.vmax
                || b.vm <= 0.
            {
                return Err(format!("invalid bus {}", b.id));
            }
        }
        for g in &self.gens {
            if g.bus >= n
                || ![g.p, g.q, g.pmin, g.pmax, g.qmin, g.qmax, g.c2, g.c1, g.c0]
                    .into_iter()
                    .all(f64::is_finite)
                || g.pmin > g.pmax
                || g.qmin > g.qmax
            {
                return Err("invalid generator".into());
            }
        }
        fn root(parent: &mut [usize], mut i: usize) -> usize {
            while parent[i] != i {
                parent[i] = parent[parent[i]];
                i = parent[i];
            }
            i
        }
        let mut parent: Vec<_> = (0..n).collect();
        for l in &self.branches {
            if l.f >= n
                || l.t >= n
                || l.f == l.t
                || ![l.r, l.x, l.b, l.tap, l.shift, l.rate, l.amin, l.amax]
                    .into_iter()
                    .all(f64::is_finite)
                || l.tap <= 0.
                || l.r.hypot(l.x) == 0.
                || l.rate < 0.
                || l.amin > l.amax
                || l.y().iter().any(|(g, b)| !g.is_finite() || !b.is_finite())
            {
                return Err("invalid branch".into());
            }
            let f = root(&mut parent, l.f);
            let t = root(&mut parent, l.t);
            parent[f] = t;
        }
        let reference = self
            .buses
            .iter()
            .position(|b| b.kind == Kind::Slack)
            .unwrap();
        let island = root(&mut parent, reference);
        for (i, b) in self.buses.iter().enumerate() {
            if root(&mut parent, i) != island {
                return Err(format!("bus {} disconnected from reference", b.id));
            }
        }
        Ok(())
    }
}
