# acopf-rs

Sparse AC power flow, economic dispatch and convex lower bounds for balanced transmission networks. The Rust library and CLI share a per-unit network model.

## Run

Build with stable Rust and a C compiler for SuiteSparse KLU. From the checkout, run

```sh
cargo build --release --bins
target/release/acopf-cli newton cases/case14.m
target/release/acopf-cli polar cases/case9.m
target/release/acopf-cli qc cases/case118.m
```

| Mode | Calculation |
| --- | --- |
| `newton` | Polar Newton–Raphson with a sparse analytical Jacobian |
| `xb`, `bx` | Stott–Alsac fast decoupled flow with separate constant angle and magnitude factors |
| `polar`, `rect` | Nonlinear AC-OPF with polar or rectangular voltages |
| `socp`, `qc` | Voltage-product SOCP or quadratic convex relaxation |

The CLI prints the objective, iteration count, bus voltages and prices, then online generator dispatch in MW and MVAr. Angles are in degrees. Empty fields mean unavailable. For case9, polar OPF gives 5296.6862 and the SOCP dual estimate is 5296.6661 in case cost units.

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

- Complex taps and line charging enter the π-model admittance matrix. Nodal injection is $S_i=V_i\overline{(YV)_i}$. Power flow switches a regulated bus to PQ at aggregate reactive limits and moves the slack when necessary. Pass `Oltc` controls to `power_flow_with_taps` for discrete ratio changes between solves. The signed step specifies the move for low voltage.
- OPF minimizes $\sum_g (c_{2g}P_g^2+c_{1g}P_g+c_{0g})$ subject to nodal balances, generator P/Q limits, voltage bounds, angle differences and $P_{ij}^2+Q_{ij}^2\le S_{max}^2$ at both line ends. A Mehrotra predictor and corrector share a sparse KLU factorization. Local second derivatives assemble the exact Lagrangian Hessian. Taps and shifts are fixed during OPF.
- Clarabel solves the convex models. SOCP replaces $W_{ij}=V_i\overline{V_j}$ with $|W_{ij}|^2\le W_{ii}W_{jj}$. [Coffrin, Hijazi and Van Hentenryck’s QC formulation](https://arxiv.org/abs/1502.07847) adds voltage-square envelopes, McCormick products and trigonometric envelopes. For angle domains outside ±90°, this implementation uses a weaker sine/cosine disk. SOCP has no bus angles.

## Measured kernel performance

[Same-host measurements and raw samples](benchmarks/results.json) on Apple M5 Max, case118. Each call converts polar voltages to all nodal P and Q injections. All implementations prepare admittances before timing. Rust and C reuse buffers, and SciPy multiplies a complex CSR matrix. Each median covers 11 blocks of 8,192 calls after one warmup block. Process startup, parsing and assembly are excluded.

| Implementation | Median ns/call | Time divided by Rust time |
| --- | ---: | ---: |
| Rust release | 539.546 | 1.00× |
| Clang C `-O3` | 554.321 | 1.03× |
| NumPy/SciPy | 3,267.644 | 6.06× |

These timings cover the injection kernel only. Small differences from C can change with host load. The gate checks every component within 1e-11 pu and requires identical SHA-256 digests after rounding to 1e-9 pu.

## Validation and limits

Run `scripts/verify.sh` locally with Cargo, Clippy, rustfmt, Clang and uv. It runs release tests, compares both OPF formulations against PYPOWER on cases 9, 14 and 118, regenerates benchmark results and rejects hosted workflows and tracked runner files.

- Input supports literal [MATPOWER v2 matrices](https://matpower.org/doc/ref-manual/legacy/functions/caseformat.html), one connected network with one reference, and one constant, linear or quadratic active cost per generator. MATLAB code, piecewise costs, reactive costs and generator capability curves are outside the model. Relaxations require convex costs.
- Nonlinear convergence is local. Relaxed dispatch can violate AC physics. Dual objectives are numerical lower-bound estimates subject to solver tolerances. Relaxation prices are duals of the relaxed model.
- On PGLib case2000_goc, both nonlinear formulations and QC solved. SOCP returned `AlmostSolved` and the API withheld the bound. Newton required revised generator setpoints for the tested recovery. See the [ledger](docs/CODEBASE_LEDGER.md) for the data source and reproduction details. Performance at 30,000 buses remains unverified.

[MIT](LICENSE) covers this project's code. [MATPOWER cases](https://github.com/MATPOWER/matpower/tree/244995c665425097404df6e929fade55d53b7b3c/data) retain their [upstream notice](cases/LICENSE). Dependencies retain their own licenses.
