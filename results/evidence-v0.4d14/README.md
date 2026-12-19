# D14 nested remaining-mixture evidence

Campaign run [50482729333](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50482729333); source commit `4089333b6b43aba2f58b9a809de199f723401a5e`. All 53 regression tests passed. All 20 registered donor/condition pairs and both fine/extra grids passed independent raw-artifact audit, with zero missing pairs and zero numerical failures. 22,988,800 local kinetic-state evaluations, 10,800 nested/pair shares and 34,560 conditional shares in the aggregate. No new flame solves or mechanism modifications. Exact CI aggregate ZIP, compact tables and provenance with all twenty raw artifact/member identities plus aggregate hash are archived here. All five regenerated CSV tables agree with completed CI aggregate at rtol 1e-10 and atol 1e-15, round-trip CSV parsing; summary JSON matches exactly.

## Primary condition
Measured CH3 spatial window at 5 atm, nominal 25% H2, phi 1.2. Symmetric average over donor and RMech2 fixed-state chemical rates, in 10^-3 kmol m^-2 s^-1:
| Donor | CH4 | H2 | O2 | H2O | COx | Minor | Other total |
|---|---:|---:|---:|---:|---:|---:|---:|
| GRI30 | 4.4203 | 0.3248 | -0.0355 | 0.0507 | 0.0068 | 0.0205 | 4.7877 |
| RMech1 | 7.7445 | 0.2979 | -0.1573 | 0.0579 | 0.0082 | -0.0195 | 7.9316 |
| CRECK first | 7.8854 | 0.3313 | -0.1964 | 0.0579 | 0.0118 | -0.0013 | 8.0888 |
| CRECK last | 7.8599 | 0.3346 | -0.1961 | 0.0570 | 0.0119 | -0.0011 | 8.0663 |

| Donor | CH4/other share | H×CH4 | H×other | CH4 share of H×other | OH×CH4 | OH×other | CH4 share of OH×other |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| GRI30 | 92.33% | -1.7735 | -1.7786 | 99.71% | -0.8350 | -0.8351 | 99.98% |
| RMech1 | 97.64% | -4.5398 | -4.5457 | 99.87% | -3.4744 | -3.4744 | ~100% |
| CRECK first | 97.49% | -4.7602 | -4.7644 | 99.91% | -3.4003 | -3.4003 | ~100% |
| CRECK last | 97.44% | -4.7461 | -4.7501 | 99.91% | -3.3768 | -3.3768 | ~100% |

These ratios are signed contribution/parent contrast ratios, not shares of absolute activity or statistical variance. The nested six-pool shares exactly reconstruct the D13 other Shapley value, and the child pair contrast shares reconstruct D13 H/O/OH/CH3+other contrasts.

Across all 20 measured-window cases, methane is largest by absolute nested other share in 19/20. The lean 1 atm GRI30 case is the exception: minor species share -0.0612e-3 kmol m^-2 s^-1 versus total other -0.0612e-3 and methane +0.0001e-3. Across eight rich comparisons methane's signed share of total other is 92.33–99.83%, H×other share 99.17–99.91%, OH×other approximately 99.97–100%. The GRI30 other pool is negative in all three lean cases, while the other donors' lean other pool is positive; methane's sign and minor contributions remain regime dependent. Thus the rich-condition finding is strong across tested mechanisms but not a universal conclusion about flames.

## Numerical acceptance

Maximum fine-extra change across every integrated vertex, conditional share, nested share and pair split: 0.28532% (5% gate). D13 all 32 pointwise CH3 boundary vertex rates replay exactly on all 40 grids (maximum scaled difference zero in these recorded executions). Max integrated D13 aggregate attribution replay 3.18e-16 scaled; conditional/nested/Möbius closure 6.56e-16. Max intrinsic closure 1.40e-15; elemental closure 9.44e-16; all-species gross/net closure 2.42e-15. Minimum AR mole fraction 0.699160; maximum AR displacement from donor 0.0372971 (3.73 percentage points); maximum mole-fraction closure error 6.67e-16.

## Decision and limitations

D14 is a hierarchical, conditional source attribution of the D13 state term, not new flame solutions or an ordinary ten-player Shapley game. The grouping of CO and CO2 and the residual minor group were design choices; AR compensation is not elemental inventory preservation and affects third-body kinetics. This study reports local CH3 rate attribution only, not a causal explanation for concentration or evidence of improved model accuracy.

**D15 next:** Resolve reaction families behind the CH4 child share, H×CH4 and OH×CH4. A source-resolved conditional attribution on the same D14 vertices can distinguish direct methane abstraction families from competing pathways, reconstruct the archived D14 gross/net rates and hierarchical shares, and separate the exceptional minor-species-dominated lean GRI case. Pre-register scope/gates, retain atom/rate closure, and do not infer flame concentration causality from fixed-state rate attribution.
