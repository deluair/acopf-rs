//! Print raw block durations (ns), then per-bus injections, for benchmarks/check.py.
use acopf_core::Case;
use std::{env, fs, hint::black_box, time::Instant};

fn main() -> Result<(), String> {
    let mut args = env::args().skip(1);
    let path = args.next().ok_or("usage: bench CASE RUNS REPEATS")?;
    let mut count = || {
        args.next()
            .and_then(|s| s.parse::<usize>().ok())
            .filter(|&n| n > 0)
            .ok_or("expected positive integer")
    };
    let runs = count()?;
    let repeats = count()?;
    let case = Case::parse(&fs::read_to_string(path).map_err(|e| e.to_string())?)?;
    let vm: Vec<_> = case.buses.iter().map(|b| b.vm).collect();
    let va: Vec<_> = case.buses.iter().map(|b| b.va).collect();
    let network = acopf_core::Network::build(&case);
    let mut p = vec![[0.; 2]; vm.len()];
    let mut q = vec![[0.; 2]; vm.len()];
    for run in 0..=runs {
        let start = Instant::now();
        for _ in 0..repeats {
            network.injections(black_box(&vm), black_box(&va), &mut p, &mut q);
            black_box((&p, &q));
        }
        let nanos = start.elapsed().as_nanos();
        if run > 0 {
            println!("{nanos}");
        }
    }
    for [active, reactive] in q {
        println!("{active} {reactive}");
    }
    Ok(())
}
