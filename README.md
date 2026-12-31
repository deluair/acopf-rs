# acopf-rs

Sparse AC power flow, economic dispatch and convex lower bounds for balanced transmission networks. The Rust library and CLI share a per-unit network model.

## Run

Build with stable Rust and a C compiler for SuiteSparse KLU. From the checkout, run

```sh
cargo build --release --bins
target/release/acopf-cli newton cases/case14.m
target/release/acopf-cli polar cases/case9.m
target/release/acopf-cli qc cases/case118.m
target/release/acopf-cli profile cases/case9.m data/ercot_hourly_2025.csv > /tmp/ercot-case9.csv
```

| Mode | Calculation |
| --- | --- |
| `newton` | Polar Newton–Raphson with a sparse analytical Jacobian |
| `xb`, `bx` | Stott–Alsac fast decoupled flow with separate constant angle and magnitude factors |
| `polar`, `rect` | Nonlinear AC-OPF with polar or rectangular voltages |
| `socp`, `qc` | Voltage-product SOCP or quadratic convex relaxation |
| `profile` | Chronological XB flow with hourly demand from CSV or JSON |

Single-case modes print cost or a dual bound, iteration count, bus voltages and prices, then online generator dispatch in MW and MVAr. Angles are in degrees. Empty fields mean unavailable. For case9, polar OPF gives 5296.6862 and the SOCP dual estimate is 5296.6661 in case cost units.

## Library

Add `acopf-core = { path = "crates/acopf-core" }` from the workspace root.

```rust
use acopf_core::{opf, power_flow, relax, Case, Coordinates, Method, Relaxation};

fn main() -> Result<(), String> {
    let input = std::fs::read_to_string("cases/case9.m").map_err(|e| e.to_string())?;
    let grid = Case::parse(&input)?;
    let pf = power_flow(&grid, Method::Newton, &[])?;
    let dispatch = opf(&grid, Coordinates::Rectangular)?;
    let bound = relax(&grid, Relaxation::Socp)?;
    println!("V1={} pu, cost={}, dual={}", pf.vm[0], dispatch.cost, bound.cost);
    Ok(())
}
```

Bus and branch references are zero-based vector indices. `Bus::id` preserves the input identifier. Powers, ratings and voltages use per unit, angles use radians, and polynomial coefficients apply to per-unit active generation. Active and reactive balance multipliers are rescaled to cost per MW and MVAr. For repeated evaluations, build a `Network` once and pass reusable rectangular-voltage and output buffers to `Network::injections`.

## Model

- Complex taps and line charging enter the π-model admittance matrix. Nodal injection is $S_i=V_i\overline{(YV)_i}$. Newton backtracks to keep voltage magnitudes positive and reduce the largest power mismatch. Power flow switches a regulated bus to PQ at aggregate reactive limits and moves the slack when necessary. Pass `Oltc` controls to `power_flow_with_taps` for discrete ratio changes between solves. The signed step specifies the move for low voltage.
- OPF minimizes $\sum_g (c_{2g}P_g^2+c_{1g}P_g+c_{0g})$ subject to nodal balances, generator P/Q limits, voltage bounds, angle differences and $P_{ij}^2+Q_{ij}^2\le S_{max}^2$ at both line ends. A Mehrotra predictor and corrector share a sparse KLU factorization. Local second derivatives assemble the exact Lagrangian Hessian. Taps and shifts are fixed during OPF.
- Clarabel solves the convex models. SOCP replaces $W_{ij}=V_i\overline{V_j}$ with $|W_{ij}|^2\le W_{ii}W_{jj}$. [Coffrin, Hijazi and Van Hentenryck’s QC formulation](https://arxiv.org/abs/1502.07847) adds voltage-square envelopes, McCormick products and trigonometric envelopes. For angle domains outside ±90°, this implementation uses a weaker sine/cosine disk. SOCP has no bus angles.

## Hourly demand in 2025

The [two hourly extracts](data/MANIFEST.md) cover 8,760 hours each. They use adjusted [EIA-930](https://www.eia.gov/electricity/930-content/about.html) demand and wind and solar generation without integrated battery storage. The extracts interpolate 24 ERCOT hours and one PJM hour. Timestamps mark hour starts in local standard time. Annual energy is the sum of hourly mean power times one hour. Net demand here subtracts wind and solar only.

| Area | Demand (MWh) | Wind + solar (MWh) | Peak demand (MW) | Peak hour | Peak net demand (MW) | Net peak hour |
| --- | ---: | ---: | ---: | --- | ---: | --- |
| ERCOT | 487,957,087 | 182,609,250 | 83,597 | 2025-08-18 16:00 | 69,167 | 2025-02-20 07:00 |
| PJM | 843,194,057 | 56,796,731 | 160,560 | 2025-06-23 16:00 | 150,466 | 2025-06-24 18:00 |

ERCOT’s demand peaked in August, but subtracting wind and solar moved the peak to a February morning. PJM’s net peak came the evening after its June demand peak.

### Run a profile

`profile` maps each hour’s **gross demand divided by that profile’s peak** to the case’s P and Q loads and active generator setpoints. The slack balances losses. This preserves the case’s spatial load distribution and power factors. The voltage outputs are scenarios on the supplied MATPOWER network. They do not describe observed ERCOT or PJM bus conditions.

CSV headers or JSON array records must supply a zero-based sequential `hour_idx`, a consecutive hourly `lst_timestamp` in `YYYY-MM-DD HH:MM` format and nonnegative `demand_mw`. Other columns are ignored by the solver. Blank fields, JSON nulls and the strings `NA` or `NaN` inside a trace are linearly interpolated. Missing endpoints, infinite demand, broken chronology and all-zero profiles fail. The CLI reports interpolation and Q-limit counts on stderr. Its CSV output gives hour, timestamp, demand, scale, external bus ID, voltage magnitude in pu and angle in degrees.

The library accepts the same text through `Profile::parse`. Pass `Profile::peak_factors()` to `ProfileFlow::solve` with a reusable slice of `[f64; 2]` pairs in hour-major bus order. Library angles are in radians. Choose XB or BX when preparing the solver. Each trace starts from the case voltages. A Q violation triggers a separate solve with regulator switching and a reset before the next hour.

## Same-host AC power flow benchmark

[Raw timings, versions, input hashes and parity errors](benchmarks/results.json) on Apple M5 Max, 2026-12-31 UTC. One timed block solves both complete traces in order on [case9](cases/case9.m), or 17,520 hourly flows and 157,680 bus-hours. Medians cover seven single-threaded blocks after one warmup. The ratio divides each engine’s time by Rust’s time. Errors are maximum absolute differences from SciPy before rounding.

| Engine | Median ms/block | Time / Rust | Voltage error (pu) | Angle error (rad) | AC mismatch (pu) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Rust + KLU | 25.533083 | 1.000× | 1.206e-13 | 2.843e-13 | 1.0003e-12 |
| Clang C + KLU | 28.997000 | 1.136× | 4.885e-15 | 2.844e-13 | 1.001e-12 |
| Python + NumPy/SciPy | 1,710.268375 | 66.982× | 0 | 0 | 9.9973e-13 |

All engines use chronological XB with warm starts and a 1e-12 pu stopping threshold. Timing includes iterations, reactive-limit checks and voltage output to memory. It excludes startup, parsing, network assembly, factorization and serialization. Rust uses native CPU code generation, optimization level 3, fat LTO and one codegen unit. Clang uses `-O3 -mcpu=native` on this host. Both link the same KLU build. Rust reuses angle-dependent branch coefficients across each magnitude correction. C recomputes rectangular injections. SciPy uses PYPOWER’s matrices and cached SuperLU factors. Rscript was absent from PATH.

The gate independently recomputes P and Q balance from the complex bus admittance matrix, checks regulator limits and requires pairwise agreement within 1e-10 pu and 1e-10 rad. All three SHA-256 digests match after rounding voltage pairs to 1e-8. PYPOWER Newton independently checks each profile’s minimum and peak demand hours. No Q switching was required in the timed traces. These timings apply to repeated small-network power flows. They do not measure OPF, large-network scaling or commercial software.

## Validation and limits

Run `./scripts/verify.sh` locally with Cargo, Clippy, rustfmt, Clang and uv. It checks formatting, release tests, PYPOWER parity, data checksums, empirical timings and Git hygiene. Fresh results go to `target/release/results.json` by default. To publish new measurements, run `./scripts/verify.sh --record` to replace the tracked JSON, then refresh the tables from that file.

- Both OPF coordinates are compared to PYPOWER on cases 9, 14 and 118. Absolute tolerances are 1e-5 for cost, 1e-6 for bus voltage, angle and price fields, and 2e-5 for generator MW and MVAr. The largest measured cost difference was 1.3626e-06 case cost units. The tighter hourly voltage comparison is a separate calculation.
- Input supports literal [MATPOWER v2 matrices](https://matpower.org/doc/ref-manual/legacy/functions/caseformat.html), one connected network with one reference, and one constant, linear or quadratic active cost per generator. MATLAB code, piecewise costs, reactive costs and generator capability curves are outside the model. Relaxations require convex costs.
- Nonlinear convergence is local. Small singular systems report SVD rank when available and withhold the solution. Relaxed dispatch can violate AC physics. Dual objectives are numerical lower-bound estimates subject to solver tolerances. Relaxation prices are duals of the relaxed model.
- In the [earlier manual check](docs/CODEBASE_LEDGER.md) on PGLib case2000_goc, both nonlinear formulations and QC solved. SOCP returned `AlmostSolved` and the API withheld the bound. Newton required revised generator setpoints for the tested recovery. Performance at 30,000 buses remains unverified.

[MIT](LICENSE) covers this project's code. [MATPOWER cases](https://github.com/MATPOWER/matpower/tree/244995c665425097404df6e929fade55d53b7b3c/data) retain their [upstream notice](cases/LICENSE). Dependencies retain their own licenses.
