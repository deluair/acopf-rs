use acopf_core::*;
fn main() -> Result<(), String> {
    let mut args = std::env::args().skip(1);
    let usage = "usage: acopf-cli <newton|xb|bx|polar|rect|socp|qc> case.m";
    let mode = args.next().ok_or(usage)?;
    let file = args.next().ok_or(usage)?;
    if args.next().is_some() {
        return Err(usage.into());
    }
    let c = Case::parse(&std::fs::read_to_string(file).map_err(|e| e.to_string())?)?;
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
