use acopf_core::*;
const CASES: [&str; 3] = [
    include_str!("../../../cases/case9.m"),
    include_str!("../../../cases/case14.m"),
    include_str!("../../../cases/case118.m"),
];

fn balanced(c: &Case, s: &Solution, optimal: bool) {
    let n = c.buses.len();
    let mut p = vec![0.; n];
    let mut q = p.clone();
    c.injections(&s.vm, &s.va, &mut p, &mut q);
    let mut pq = vec![[0.; 2]; n];
    Network::build(c).injections(&s.vm, &s.va, &mut vec![[0.; 2]; n], &mut pq);
    for (i, b) in c.buses.iter().enumerate() {
        assert!((pq[i][0] - p[i]).abs() < 1e-11 && (pq[i][1] - q[i]).abs() < 1e-11);
        p[i] += b.pd;
        q[i] += b.qd;
        if optimal {
            assert!((b.vmin - 1e-8..=b.vmax + 1e-8).contains(&s.vm[i]))
        }
    }
    for (k, g) in c.gens.iter().enumerate() {
        p[g.bus] -= s.pg[k];
        q[g.bus] -= s.qg[k];
        assert!((g.qmin - 1e-8..=g.qmax + 1e-8).contains(&s.qg[k]));
        if optimal {
            assert!((g.pmin - 1e-8..=g.pmax + 1e-8).contains(&s.pg[k]))
        }
    }
    assert!(p.iter().chain(&q).all(|v| v.abs() < 1e-8));
    if optimal {
        for l in &c.branches {
            let d = s.va[l.f] - s.va[l.t];
            assert!((l.amin - 1e-8..=l.amax + 1e-8).contains(&d));
            if l.rate > 0. {
                assert!(loading(l, s) <= l.rate + 1e-8)
            }
        }
    }
}
fn loading(l: &Branch, s: &Solution) -> f64 {
    let [a, b, c, d] = l.y();
    [(l.f, l.t, a, b), (l.t, l.f, d, c)]
        .into_iter()
        .map(|(i, j, y, z)| {
            let (sn, cs) = (s.va[j] - s.va[i]).sin_cos();
            let re = y.0 * s.vm[i] + (z.0 * cs - z.1 * sn) * s.vm[j];
            let im = y.1 * s.vm[i] + (z.1 * cs + z.0 * sn) * s.vm[j];
            s.vm[i] * re.hypot(im)
        })
        .fold(0., f64::max)
}
#[test]
fn sparse_power_flows() {
    for src in CASES {
        let c = Case::parse(src).unwrap();
        let nr = power_flow(&c, Method::Newton, &[]).unwrap();
        balanced(&c, &nr, false);
        for method in [Method::Xb, Method::Bx] {
            let fd = power_flow(&c, method, &[]).unwrap();
            balanced(&c, &fd, false);
            assert!(fd
                .vm
                .iter()
                .chain(&fd.va)
                .zip(nr.vm.iter().chain(&nr.va))
                .all(|(a, b)| (a - b).abs() < 1e-7));
        }
    }
}
#[test]
fn reference_reassignment_and_tap_control() {
    let mut c = Case::parse(CASES[1]).unwrap();
    let nr = power_flow(&c, Method::Newton, &[]).unwrap();
    assert_eq!(nr.qg[0], c.gens[0].qmin);
    assert!((nr.vm[0] - c.buses[0].vm).abs() > 1e-3);
    let k = c.branches.iter().position(|l| l.tap != 1.).unwrap();
    let l = &mut c.branches[k];
    let control = Oltc {
        branch: k,
        bus: l.t,
        target: nr.vm[l.t],
        min: l.tap,
        max: 1.,
        step: l.tap - 1.,
        deadband: 1e-5,
    };
    l.tap = 1.;
    let (result, taps) = power_flow_with_taps(&c, Method::Newton, &[control]).unwrap();
    assert_eq!(taps[k], control.min);
    assert!((result.vm[control.bus] - control.target).abs() <= control.deadband);
}
#[test]
fn dispatch_and_dual_bounds() {
    for src in CASES {
        let c = Case::parse(src).unwrap();
        let a = opf(&c, Coordinates::Polar).unwrap();
        let b = opf(&c, Coordinates::Rectangular).unwrap();
        balanced(&c, &a, true);
        balanced(&c, &b, true);
        assert!((a.cost - b.cost).abs() < 1e-5);
        let soc = relax(&c, Relaxation::Socp).unwrap();
        let qc = relax(&c, Relaxation::Qc).unwrap();
        assert!(
            soc.cost <= a.cost + 1e-5 && qc.cost <= a.cost + 1e-5 && qc.cost >= soc.cost - 1e-3
        );
    }
}
#[test]
fn congested_phase_shifting_transformer() {
    let mut c = Case::parse(CASES[0]).unwrap();
    let s = opf(&c, Coordinates::Polar).unwrap();
    let l = &mut c.branches[0];
    l.shift = s.va[l.f] - s.va[l.t];
    l.rate = loading(l, &s) * 0.95;
    for method in [Method::Newton, Method::Xb, Method::Bx] {
        balanced(&c, &power_flow(&c, method, &[]).unwrap(), false);
    }
    for mode in [Coordinates::Polar, Coordinates::Rectangular] {
        let t = opf(&c, mode).unwrap();
        balanced(&c, &t, true);
        assert!((loading(&c.branches[0], &t) - c.branches[0].rate).abs() < 1e-6);
    }
}
#[test]
fn nodal_price_sensitivity() {
    let mut c = Case::parse(CASES[0]).unwrap();
    for l in &mut c.branches {
        l.amax = 30_f64.to_radians();
        l.amin = -l.amax;
    }
    let solve = [
        |c: &Case| opf(c, Coordinates::Polar),
        |c: &Case| relax(c, Relaxation::Socp),
        |c: &Case| relax(c, Relaxation::Qc),
    ];
    for f in solve {
        let s = f(&c).unwrap();
        for (reactive, price) in [(false, s.lmp_p[4]), (true, s.lmp_q[4])] {
            let cost = |delta: f64| {
                let mut perturbed = c.clone();
                let b = &mut perturbed.buses[4];
                if reactive {
                    b.qd += delta / c.base
                } else {
                    b.pd += delta / c.base
                }
                f(&perturbed).unwrap().cost
            };
            let diff = (cost(0.01) - cost(-0.01)) / 0.02;
            assert!((diff - price).abs() < 1e-3, "{diff} {price}");
        }
    }
}
#[test]
fn reject_invalid_inputs() {
    let mut c = Case::parse(CASES[0]).unwrap();
    c.branches[0].tap = 0.;
    assert!(opf(&c, Coordinates::Polar).is_err());
    assert!(relax(&c, Relaxation::Qc).is_err());
    assert!(power_flow(&c, Method::Newton, &[]).is_err());
    assert!(Case::parse(&CASES[0].replace("mpc.baseMVA = 100", "mpc.baseMVA = NaN")).is_err());
}
