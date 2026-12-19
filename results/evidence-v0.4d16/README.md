# D16 — verified native methane-abstraction response

[Registered protocol](../../docs/burner-d16-abstraction-response-v0.4d16.md). [Original solver campaign](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50487865221), [corrected independent CI aggregate](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50510255122). The original workflow's optional numeric CSV parsing could misclassify valid raw slots; the corrected aggregator uses typed missing numeric values, and independently matched all tables without rerunning the flame solutions.

## Acceptance

- 61 regression tests passed. 25/25 configuration-condition slots, 950 steady native states on 50 grids, zero numerical-gate failures.
- D12 native replay maximum 4.2330e-8, D7 source-cell replay 5.7921e-8, D10 native family-balance replay 2.2875e-8 (peak/gross-scaled).
- Max profile grid difference 1.51655% (3% gate), max family-rate budget grid difference 0.329988% (5% gate), max native CH3 return-to-unity residual 3.92085e-8.
- Max mass-flux residual 3.12058e-13, composition residual 4.862999e-12, prescribed temperature residual 4.54747e-13 K.
- 972/972 measured-profile derivative vectors, including 75/75 CH3 vectors, cleared the resolution screen. 1940/2094 scalar derivatives resolved, including 300/300 CH3 metrics; 154 non-CH3 scalar responses are explicitly unresolved.
- All seven CSVs and summary match an independent reconstruction from raw states within rtol 1e-10 / atol 1e-15, and all 25 raw ZIP digests match CI. Provenance pins the exact artifact IDs, ZIP digests and member hashes for the baseline states and manifests. ZIP contains all seven tables and summary. Raw solver arrays are retained in separate CI artifacts (expiration applies).

## Primary rich case: 5 atm, nominal 25% H2, phi 1.2

Resolved central derivative of CH3 NRMSE (RMSE divided by measured peak) with respect to log reaction-rate multiplier:

| Mechanism | H abstraction | OH abstraction | O abstraction |
|---|---:|---:|---:|
| GRI30 | 0.064968 | 0.098699 | 0.074950 |
| RMech1 | 0.056360 | 0.095064 | 0.079645 |
| RMech2 | 0.091148 | 0.605333 | 1.021443 |
| CRECK159 first | 0.062204 | 0.103383 | 0.056178 |
| CRECK159 last | 0.063042 | 0.104366 | 0.056455 |

OH is the largest absolute CH3 NRMSE derivative in 20/25 slots; O in 5/25, H in none. The primary RMech2 O derivative exceeds the OH and H derivatives, unlike the donors; the D15 fixed-state attribution is not a sensitivity ranking. All primary derivatives positive, but the lean GRI30 1-atm H and OH NRMSE derivatives negative. The largest observed CH3 NRMSE reduction among the preregistered individual perturbations at the primary condition is 0.42–0.52% for donors and 1.06% for RMech2 (O, exp(-0.1)). RMech2 NRMSE goes from 9.5680 to 9.4667 in that perturbation. Across all conditions the largest reductions by model are 2.60% (GRI30), 4.39% (RMech1), 3.46% (RMech2), 5.40% (both CRECK policies). These are descriptive extrema, not fitted multipliers or validation of a correction.

## Scope and limitations

Measured temperature is prescribed, transport remains mixture-averaged with Soret disabled, and only the individual native reversible families are perturbed. The native source-specific RMech2 checkpoint is chosen from the pinned GRI30 D12 comparison by fixed rule. Both CRECK policies share chemical mechanism and are not independent kinetic evidence. Resolution gates are numerical, not statistical confidence intervals. No thermal response, freely propagating flame, uncertainty calibration, or general chemical kinetics correction is inferred. No rate fitting or source mechanism modification.
