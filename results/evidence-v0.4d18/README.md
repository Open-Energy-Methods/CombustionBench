# D18 — independently verified native methyl consumption-family response

[Registered protocol](../../docs/burner-d18-methyl-sink-v0.4d18.md) · [Baseline-only evidence](../evidence-v0.4d18-baseline/README.md) · [CI campaign](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50543976513).

## Numerical qualification
- 70 regression tests; 27/27 CI jobs succeeded. 25/25 primal slots accepted; no failed numerical gates or missing cases.
- 2,030 native solves (50 baseline replays, 1,320 nonzero perturbations, 660 restoration controls); 50 native grids. Seven registered families, 165 present family-condition pairs, 10 structurally absent pairs.
- All ten tables and summary independently recomputed from digest-verified raw arrays and pinned D16 baselines, with worker and CI aggregate agreement at rtol 1e-10 / atol 1e-15.
- Maximum sampled profile grid difference 1.52808%; required family/total budget grid difference 0.371968%; D10 original budget replay 3.98673e-09.
- CH3 source closure 3.64467e-15; mass residual 5.09899e-13; composition residual 6.05038e-12; native CH3 unity restoration 4.3902e-08; D16 matched metric replay 1.91235e-09.
- 2147/2148 total profile-response metrics resolved, including all 165 CH3 vectors; 4164/4626 scalar responses resolved including 650/660 CH3 scalar responses. Unresolved are retained.

## Primary rich-flame condition — 5 atm, nominal 25% H2, phi 1.2
Best sampled individual bounded perturbation per mechanism. Descriptive only, not optimized or calibrated.

| Mechanism | Family, log-rate shift | Baseline CH3 NRMSE | Native CH3 NRMSE | Relative reduction |
|---|---|---:|---:|---:|
| CRECK159_first | 2CH3_assoc_C2H6__plus_10 | 1.951645 | 1.888687 | 3.2259% |
| CRECK159_last | 2CH3_assoc_C2H6__plus_10 | 1.957760 | 1.894760 | 3.2180% |
| GRI30 | CH3+HO2__plus_10 | 2.262644 | 2.214544 | 2.1258% |
| RMech1 | 2CH3_assoc_C2H6__plus_10 | 2.192406 | 2.121795 | 3.2207% |
| RMech2 | CH3+OH__plus_10 | 9.568008 | 9.212644 | 3.7141% |

The primary RMech2 hydroxyl-consumption-family derivative of CH3 NRMSE is -3.500267 per unit log multiplier (central .05, refined grid). Its +.10 log multiplier gives 3.7141% reduction, greater than the primary D17 all-negative coupled abstraction corner (1.8194%) but still leaves a large error. Donor 2CH3 to C2H6 family derivatives are negative (-0.453 to -0.710); RMech2 has no native 2CH3 association or other 2CH3 family. Absence is structural, not a measured zero derivative. An absent-family intervention is not evaluated and its impact is not established by this study.

## Scope
Prescribed-temperature burner-flame sensitivities with fixed boundary conditions and actual native mechanisms; no mechanism edits, pressure-only intervention, rate fitting, statistical uncertainty quantification or claim of corrected mechanism. CRECK transport variants share chemistry. Bounded intervention extrema do not establish causal attribution of model discrepancy. Source rate activity sums preserve signed contributions; see the full aggregate for 1,320 frozen-rate versus native-state net responses.

Exact CI aggregate, raw ZIP identity and selected member hashes are retained. The complete raw arrays are available via the linked CI artifacts until expiry.
