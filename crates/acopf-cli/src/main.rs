use acopf_core::*;
fn main() -> Result<(), String> {
    let mut args = std::env::args().skip(1);
    let usage =
        "usage: acopf-cli <newton|xb|bx|polar|rect|socp|qc|profile> case.m [hours.csv|hours.json]";
    let mode = args.next().ok_or(usage)?;
    let file = args.next().ok_or(usage)?;
    let profile = args.next();
    if args.next().is_some() || (mode == "profile") != profile.is_some() {
        return Err(usage.into());
    }
    let c = Case::parse(&std::fs::read_to_string(file).map_err(|e| e.to_string())?)?;
    if let Some(path) = profile {
        let data = Profile::parse(&std::fs::read_to_string(path).map_err(|e| e.to_string())?)?;
        let scale = data.peak_factors();
        let n = c.buses.len();
        let mut out = vec![[0.; 2]; n * scale.len()];
        let switched = ProfileFlow::new(&c, Method::Xb)?.solve(&scale, &mut out)?;
        eprintln!(
            "interpolated input hours: {}, Q-limit hours: {switched}",
            data.interpolated.len()
        );
        println!("hour_idx,lst_timestamp,demand_mw,scale,bus,vm_pu,va_deg");
        for (h, row) in out.chunks_exact(n).enumerate() {
            for (b, &[vm, va]) in c.buses.iter().zip(row) {
                println!(
                    "{h},{},{},{},{},{vm},{}",
                    data.timestamps[h],
                    data.demand_mw[h],
                    scale[h],
                    b.id,
                    va.to_degrees()
                );
            }
        }
        return Ok(());
    }
    let s = match mode.as_str() {
        "newton" => power_flow(&c, Method::Newton, &[]),
        "xb" => power_flow(&c, Method::Xb, &[]),
        "bx" => power_flow(&c, Method::Bx, &[]),
        "polar" => opf(&c, Coordinates::Polar),
        "rect" => opf(&c, Coordinates::Rectangular),
        "socp" => relax(&c, Relaxation::Socp),
        "qc" => relax(&c, Relaxation::Qc),
        _ => return Err(usage.into()),
    }?;
    let label = if matches!(mode.as_str(), "socp" | "qc") {
        "dual_bound"
    } else {
        "cost"
    };
    println!("{label},{}\niterations,{}", s.cost, s.iterations);
    println!("bus,vm_pu,va_deg,lmp_p,lmp_q");
    for (i, b) in c.buses.iter().enumerate() {
        let field = |v: Option<f64>| v.map(|x| x.to_string()).unwrap_or_default();
        println!(
            "{},{},{},{},{}",
            b.id,
            s.vm[i],
            field(s.va.get(i).map(|x| x.to_degrees())),
            field(s.lmp_p.get(i).copied()),
            field(s.lmp_q.get(i).copied())
        );
    }
    println!("generator,bus,pg_MW,qg_MVAr");
    for (i, g) in c.gens.iter().enumerate() {
        println!(
            "{},{},{},{}",
            i + 1,
            c.buses[g.bus].id,
            s.pg[i] * c.base,
            s.qg[i] * c.base
        )
    }
    Ok(())
}
