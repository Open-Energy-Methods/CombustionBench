# D20b — verified exact-source reconstruction campaign (D20 complete)

[GitHub Actions run 50558738348](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50558738348), implementation `f68f7d9becc9546e90f78b148c72ffdf57491297`. 12/12 jobs successful, 34 hosted tests; ten of ten branch-condition slots pass. All 1,140 new donor/reduced common-branch states independently audited using pinned D18 anchors and [preflight](../evidence-v0.4d20b-preflight/README.md); all eight aggregate CSVs reproduced locally within rtol 1e-10 atol 1e-15, not independently re-solved.

## Key results

CH3 measured-peak normalized experimental NRMSE:

| Condition | Reduced native | Reduced common + C2/excited module | Donor common + C2/excited module | Donor common + all modules |
|---|---:|---:|---:|---:|
| 1 atm H25 phi 0.8 | 1.195 | 0.764 | 0.283 | 0.370 |
| 3 atm H50 phi 0.8 | 2.628 | 1.549 | 0.975 | 0.962 |
| 3 atm H50 phi 1.2 | 5.373 | 1.971 | 1.224 | 1.253 |
| 5 atm H25 phi 1.2 | 9.568 | 2.979 | 2.141 | 2.194 |
| 5 atm H75 phi 0.8 | 1.950 | 1.176 | 0.496 | 0.477 |

C2/excited module alone on reduced common branch improves measured CH3 NRMSE in all 5 conditions, closing 47.15–86.05% of the reduced-to-native-donor RMS profile gap. With donor common definitions and C2/excited module, 84.57–97.53% closes. The pre-registered rich 5-atm case illustrates the large effect: reduced common 000 replay NRMSE 9.569, core 9.507, peroxy 9.387, C2/excited 2.979, all three 3.014. Donor common 000 NRMSE 4.884; donor common C2/excited 2.141, complete donor branch 2.194 (native donor 2.192). These are factorial endpoint comparisons, not additive causal shares, rate fitting or an optimized mechanism. The full 22-reaction C2/excited network is not interchangeable with isolated two-methyl reactions. D19 removal and D20b addition are distinct counterfactuals.

## Numerical acceptance

Maximum profile fine/extra difference 0.012114 (gate 0.03), rate budget difference 0.011118 (gate 0.05), reduced anchor replay 0.000383 (gate 0.001), donor anchor replay 0.006321 (gate 0.03), repeated path control 6.69e-7 (gate 0.001). Maximum mass residual 4.19e-13, composition residual 2.40e-12, prescribed temperature residual 4.55e-13 K, CH3 source closure 8.63e-16, dormant species mole fraction 5.66e-13. No missing or inadmissible cases.

The aggregate ZIP contains all matched source points, profiles, budgets, numerical checks, controls, anchor replays and paired CH3 contrasts. Exact per-artifact and per-raw-state SHA-256 pins in provenance. Raw arrays remain in GitHub Actions artifacts; download before retention expiry. Original source mechanisms unchanged. No optimization, no new fitted rates, no independent experimental validation or thermal/flame-speed inference. D20 is closed at the diagnostic evidence level; subsequent decomposition or external validation would be a separate research stage.
