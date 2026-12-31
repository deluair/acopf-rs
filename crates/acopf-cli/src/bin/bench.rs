//! In-process chronological AC flow timing. Output pairs follow block times.
use acopf_core::{Case, Method, Profile, ProfileFlow};
use std::{env, fs, hint::black_box, time::Instant};

fn main() -> Result<(), String> {
    let mut args = env::args().skip(1);
    let path = args.next().ok_or("usage: bench CASE RUNS PROFILE...")?;
    let runs = args
        .next()
        .and_then(|s| s.parse::<usize>().ok())
        .ok_or("missing runs")?;
    let case = Case::parse(&fs::read_to_string(path).map_err(|e| e.to_string())?)?;
    let mut solver = ProfileFlow::new(&case, Method::Xb)?;
    let mut profiles = Vec::new();
    for path in args {
        let profile = Profile::parse(&fs::read_to_string(path).map_err(|e| e.to_string())?)?;
        profiles.push((
            profile.peak_factors(),
            vec![[0.; 2]; profile.timestamps.len() * case.buses.len()],
        ));
    }
    for run in 0..=runs {
        let start = Instant::now();
        for (factors, out) in &mut profiles {
            if solver.solve(black_box(factors), out)? != 0 {
                return Err("benchmark requires unchanged regulator set".into());
            }
            black_box(out);
        }
        let nanos = start.elapsed().as_nanos();
        if run > 0 {
            println!("{nanos}");
        }
    }
    for (_, out) in profiles {
        for [vm, va] in out {
            println!("{vm} {va}");
        }
    }
    Ok(())
}
