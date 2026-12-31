# Codebase ledger

## 2026-12-31 · Hourly workloads and solver safeguards

### VERIFIED · Inputs and engineering assumptions

- [Data manifest](../data/MANIFEST.md) pins the 2025 extracts and both [EIA-930](https://www.eia.gov/electricity/930-content/about.html) balance files. All 17,520 timestamps matched UTC hour ends converted to local standard hour starts. Adjusted demand, wind and solar matched within 1e-8 MW after linear interpolation at the documented 25 hours. The original extraction date is unknown.
- `profile.rs` reads chronological CSV and JSON. The solver only consumes demand. The benchmark audit separately verifies wind plus solar against VRE. Manual CLI checks on the first four ERCOT rows confirmed matching CSV and JSON outputs, interpolation, rejection of infinities, missing endpoints and duplicate timestamps. Case14 exercised the Q-limit fallback.
- `ProfileFlow` scales P and Q demand and scheduled active generation by hourly demand divided by the profile peak. XB/BX reuse KLU factors, separate P and Q buffers and cached directional terms. Magnitudes change without another angle evaluation. A regulator violation runs the full switching solver and resets the warm start. The benchmark requires a fixed regulator set.
- High interpretation risk. The two areas supply independent load shapes only. Case9 remains a test network. Neither an observed grid reconstruction nor an OPF time series is available from these data.

### VERIFIED · Numerical changes

- Input validation checks unique external IDs and online connectivity before any zero-mismatch exit. Unsupported indexed MATPOWER assignments and trailing matrix transformations are rejected. Offline-only PV buses become PQ. Conflicting online voltage targets at a regulated bus fail.
- Newton reuses admittances across regulator rounds and backtracks on nonpositive magnitudes or insufficient mismatch decrease. A stalled line search reports the largest mismatch in pu.
- KLU rejects nonfinite sums and invalid column updates. For failed numeric factorizations up to order 256, a bounded SVD estimates rank at a cutoff of order times machine epsilon times the largest singular value. Larger failures retain sparse diagnostics. Singular systems return an error to avoid ambiguous prices.
- Polar OPF limits steps to preserve positive magnitudes. Rectangular OPF fixes the reference by rotating onto the positive real axis. KKT refinement checks the last corrected residual componentwise before accepting the direction.
- For finite angle intervals up to π wide, SOCP and QC project the voltage product onto the angular bisector. Its projection is at least the product of minimum voltage magnitudes times the cosine of the half-width. Clarabel gap and feasibility tolerances are 1e-10. The unchanged finite-difference nodal price gate passed after tightening them.

### VERIFIED · Local release gates

- [Measurement receipt](../benchmarks/results.json) supersedes the repeated case118 injection timings. The full workload covers 157,680 case9 bus-hours per block, one warmup and seven measurements per engine. Rust and Clang C link the same KLU archives. SciPy uses PYPOWER admittance and XB matrices with SuperLU. The gate checks all voltage pairs before rounding, complex AC balances, regulator limits, setpoints and equal rounded checksums. PYPOWER Newton checks demand extremes independently.
- Local verification passed six release integration tests and both OPF formulations against PYPOWER on cases 9, 14 and 118. The OPF tolerances differ from the 1e-10 hourly voltage gate. No hosted workflow is used.
- COULD NOT CONFIRM R performance because Rscript was absent. Large-network timing, PGLib case2000_goc with the new tolerances, and global AC optimality remain unverified. Rectangular OPF uses principal branch angle differences. Use polar coordinates for unwrapped angles.

## 2026-12-30 · Local release review (US Eastern)

| Module | Responsibility and invariants |
| --- | --- |
| `acopf-core/src/network.rs` | Literal MATPOWER import, offline filtering, external ID mapping, complex π model, independent branch-sum injections. Conductive shunts consume P and positive susceptance supplies Q. |
| `lu.rs` | KLU FFI boundary. Triplets map to sorted, duplicate-summed 32-bit CSC. Reuse requires identical entry order. The owner frees numeric and symbolic handles. |
| `pf.rs` | Newton and XB/BX, Q-limit switching, slack reassignment, discrete tap rounds. The prepared network embeds tap settings. Rebuild it after network edits. |
| `opf.rs` | Local second derivatives over four branch coordinates. Scatter Hessian blocks and Jacobians into an augmented KKT matrix, reuse factors for predictor and corrector, refine and repivot on residuals. |
| `conic.rs` | Clarabel W-space SOCP and QC. Parallel lines share a voltage product, conjugated for reverse orientation. Return dual objectives only on Solved. |
| `acopf-cli/src` | CLI writes bus and online generator tables. The bench binary times chronological XB solves inside the process. |

### VERIFIED · Release gates

- [MATPOWER inputs](https://github.com/MATPOWER/matpower/tree/244995c665425097404df6e929fade55d53b7b3c/data) checked against the pinned revision. Local case14 and case118 trim one trailing space on a comment line each.
- `scripts/verify.sh` passed formatting, Clippy with warnings denied, six release integration tests, independent OPF comparisons, cross-language injection parity, and hosted-workflow and Git artifact checks. The previous receipt is in the history of commit `7279634`.
- Cases 9, 14 and 118 passed AC balance checks below 1e-8 pu, including Q-limited power flow, both OPF coordinates, generator and voltage bounds and both branch ends. Case 14 exercised slack replacement and tap recovery. Case 9 sensitivity tests perturbed bus 5 by ±0.01 MW or MVAr under ±30° line limits. The congestion test derives a shift and rating from the solved dispatch.
- PYPOWER compares both OPF formulations against the same matrices. Its empty thermal constraint handling requires a finite substitute for unrated branches. The reference uses 9,900 MVA and checks both ends remain at least 1 MVA below that ceiling. Rust treats zero ratings as unlimited.

### VERIFIED · Additional scale check and open issues

[IEEE PES PGLib-OPF case2000_goc v23.07](https://github.com/power-grid-lib/pglib-opf/blob/master/pglib_opf_case2000_goc.m), SHA-256 `af6cec27709da1f952c330e92b4eb07e0bc1673d3dc0c2e70c7d6c96a38cca6b`. Synthetic benchmark by A. B. Birchfield et al., “Grid Structural Characteristics as Validation Criteria for Synthetic Networks,” IEEE Transactions on Power Systems, 2017. This manual check is separate from the local gate.

- Polar and rectangular OPF returned 973432.475502 rounded to six decimals. QC returned a numerical dual estimate of 970446.72 rounded to cents.
- High severity for large relaxation studies. SOCP returned AlmostSolved on this case. The API reports an error and withholds the bound.
- Newton diverged at the supplied initial dispatch. The online generation setpoints total 28,872.9205 MW against 32,972.9120006 MW demand before losses. Replacing online P, Q and voltage setpoints with the polar OPF dispatch recovered the voltage magnitudes within 2e-10 pu in six Newton iterations. This does not establish infeasibility of the original dispatch.
- COULD NOT CONFIRM performance or convergence on 30,000-bus systems.
