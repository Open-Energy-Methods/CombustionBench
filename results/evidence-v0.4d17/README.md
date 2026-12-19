# D17 — verified coupled methane-abstraction response

[Registered protocol](../../docs/burner-d17-coupled-abstraction-v0.4d17.md) · [CI campaign](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50523445850). The first run passed regression tests but stopped at the CLI flag mismatch; corrected run performed all numerical work.

## Numerical acceptance
- 65 tests passed; 25/25 primal slots accepted; 0 numerical gate failures; 0 missing.
- 2200 new states, including 200 controls; 650 distinct D16 axes reused, 53 factorial vertices per native grid on 50 grids.
- Maximum sampled profile grid difference 1.51841% and family-rate budget grid difference 0.332817%; max native CH3 independent-start/restoration discrepancy 1.73638e-08; maximum measured-cell control discrepancy 9.09625e-08.
- Max source-cell D16 metric replay 0, profile decomposition closure 4.53358e-16, mass residual 2.02094e-13, composition residual 5.08182e-12.
- 2615/2792 total mixed response metrics resolved; 373/400 CH3 metrics resolved. All unresolved mixed derivatives remain explicit.
- All seven CSVs and summary independently recomputed from exact pinned D16 axis states and D17 new raw arrays; tables match CI at rtol 1e-10 / atol 1e-15. All ZIP digests checked.

## Primary rich-flame condition
All-negative wide corner: exp(−0.10) for each family; comparison to the additive concentration-profile prediction. NRMSE normalizes RMSE by the measured peak.

| Mechanism | Baseline NRMSE | Additive NRMSE | Coupled NRMSE | Relative reduction |
|---|---:|---:|---:|---:|
| GRI30 | 2.262644 | 2.239820 | 2.239314 | 1.0311% |
| RMech1 | 2.192406 | 2.170023 | 2.169186 | 1.0591% |
| CRECK159_first | 1.951645 | 1.930190 | 1.929367 | 1.1415% |
| CRECK159_last | 1.957760 | 1.936098 | 1.935267 | 1.1489% |
| RMech2 | 9.568008 | 9.396386 | 9.393924 | 1.8194% |

## All accepted conditions
- Largest normalized absolute CH3 nonadditive profile response: 0.101338% of baseline predicted peak.
- Largest difference between actual and additive-profile NRMSE: 0.153845% of baseline NRMSE.
- Largest descriptive relative NRMSE reduction among tested vertices by mechanism (not optimization or fitted rate multiplier):
  - CRECK159_first: 8.26053%.
  - CRECK159_last: 8.26297%.
  - GRI30: 4.87959%.
  - RMech1: 8.94438%.
  - RMech2: 6.72852%.

CH3 mixed derivative resolution by metric and order:
- nrmse, order 2: 75/75.
- nrmse, order 3: 25/25.
- profile_X, order 2: 75/75.
- profile_X, order 3: 25/25.
- window_integral_X_m, order 2: 75/75.
- window_integral_X_m, order 3: 24/25.
- window_peak_X, order 2: 64/75.
- window_peak_X, order 3: 10/25.

## Scope
No fitted or modified mechanism files. The perturbations are simultaneous bounded changes to native reversible rates; temperature is prescribed, transport remains mixture-averaged with Soret disabled. CRECK transport variants share chemical mechanism. Resolution screens are numerical and use the registered opposing-corner control envelope, not confidence intervals or proof of global branch uniqueness. Additive-profile NRMSE is separated from scalar-metric additivity. Raw arrays remain in CI artifacts subject to expiration; the exact aggregate ZIP plus source-pinned raw artifact digests are retained here.
