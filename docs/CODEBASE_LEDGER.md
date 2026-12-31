# Codebase ledger

## 2026-12-30 · Local release review (US Eastern)

| Module | Responsibility and invariants |
| --- | --- |
| `acopf-core/src/network.rs` | Literal MATPOWER import, offline filtering, external ID mapping, complex π model, independent branch-sum injections. Conductive shunts consume P and positive susceptance supplies Q. |
| `lu.rs` | KLU FFI boundary. Triplets map to sorted, duplicate-summed 32-bit CSC. Reuse requires identical entry order. The owner frees numeric and symbolic handles. |
| `pf.rs` | Newton and XB/BX, Q-limit switching, slack reassignment, discrete tap rounds. The prepared network embeds tap settings. Rebuild it after network edits. |
| `opf.rs` | Local second derivatives over four branch coordinates. Scatter Hessian blocks and Jacobians into an augmented KKT matrix, reuse factors for predictor and corrector, refine and repivot on residuals. |
| `conic.rs` | Clarabel W-space SOCP and QC. Parallel lines share a voltage product, conjugated for reverse orientation. Return dual objectives only on Solved. |
| `acopf-cli/src` | CLI writes bus and online generator tables. The bench binary times repeated prepared network evaluations inside the process. |

### VERIFIED · Release gates

- [MATPOWER inputs](https://github.com/MATPOWER/matpower/tree/244995c665425097404df6e929fade55d53b7b3c/data) checked against the pinned revision. Local case14 and case118 trim one trailing space on a comment line each.
- `scripts/verify.sh` passed formatting, Clippy with warnings denied, six release integration tests, independent OPF comparisons, cross-language injection parity, and hosted-workflow and Git artifact checks. [Measurement receipt](../benchmarks/results.json).
- Cases 9, 14 and 118 passed AC balance checks below 1e-8 pu, including Q-limited power flow, both OPF coordinates, generator and voltage bounds and both branch ends. Case 14 exercised slack replacement and tap recovery. Case 9 sensitivity tests perturbed bus 5 by ±0.01 MW or MVAr under ±30° line limits. The congestion test derives a shift and rating from the solved dispatch.
- PYPOWER compares both OPF formulations against the same matrices. Its empty thermal constraint handling requires a finite substitute for unrated branches. The reference uses 9,900 MVA and checks both ends remain at least 1 MVA below that ceiling. Rust treats zero ratings as unlimited.

### VERIFIED · Additional scale check and open issues

[IEEE PES PGLib-OPF case2000_goc v23.07](https://github.com/power-grid-lib/pglib-opf/blob/master/pglib_opf_case2000_goc.m), SHA-256 `af6cec27709da1f952c330e92b4eb07e0bc1673d3dc0c2e70c7d6c96a38cca6b`. Synthetic benchmark by A. B. Birchfield et al., “Grid Structural Characteristics as Validation Criteria for Synthetic Networks,” IEEE Transactions on Power Systems, 2017. This manual check is separate from the local gate.

- Polar and rectangular OPF returned 973432.475502 rounded to six decimals. QC returned a numerical dual estimate of 970446.72 rounded to cents.
- High severity for large relaxation studies. SOCP returned AlmostSolved on this case. The API reports an error and withholds the bound.
- Newton diverged at the supplied initial dispatch. The online generation setpoints total 28,872.9205 MW against 32,972.9120006 MW demand before losses. Replacing online P, Q and voltage setpoints with the polar OPF dispatch recovered the voltage magnitudes within 2e-10 pu in six Newton iterations. This does not establish infeasibility of the original dispatch.
- COULD NOT CONFIRM performance or convergence on 30,000-bus systems.
