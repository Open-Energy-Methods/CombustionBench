# D11 interim evidence: GRI30 and RMech1 (10 of 20 intervention slots)
[Physical workflow run 50405735443](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50405735443), source commit a1eac8087cc179aaaffd66970ee523cde28eb6ec. All 39 CI verification tests passed, including a real Cantera suppression/return test. The complete GRI30 and RMech1 cohorts (five conditions each) passed independent raw-artifact audit, with zero numerical gate failures. The ten CRECK configurations/condition slots are still pending in this immutable interim snapshot; RMech2 is an unchanged structural comparison (five cases, no intervention). Every source and outcome table is preserved in the independently recomputed ZIP, and the raw artifact IDs and SHA-256 values are in provenance.json.

## Early findings
At the predeclared high-discrepancy condition (5 atm, nominal 25% H2, phi=1.2):

| Native donor | Unity sampled CH3 peak (ppm) | Suppressed sampled CH3 peak (ppm) | Peak increase | Measured-window integral increase | Peak-normalized RMSE, unity → suppressed | Fraction of donor-to-RMech2 sample-profile RMS gap closed |
|---|---:|---:|---:|---:|---:|---:|
| GRI30 | 471 | 602 | 27.8% | 37.6% | 2.263 → 3.161 | 10.6% |
| RMech1 | 529 | 862 | 63.0% | 95.7% | 2.192 → 4.357 | 23.3% |

Ablation worsened the experimental error at the primary condition, consistent with removing a net modelled CH3 sink. At the lean 1 atm/25% H2 condition, GRI30 peak instead decreases by 3.65%, while the sampled RMS gap to RMech2 decreases only 0.24%. Thus the network response is condition- and mechanism-dependent, and the missing channel alone does not recreate RMech2. RMech1 exhibits the larger response in these ten cases. These are descriptive profile-gap contrasts, not causal fractions of experimental error. No modification of RMech2 is justified by this result alone.

Maximum measured-species grid change across seven stages 1.516%; maximum target-rate budget grid change 0.399%; maximum archived D10 target-rate replay difference 5.96e-9; maximum sampled reversal discrepancy 1.61e-7. All registered gates passed. No source condition or kinetics file was modified. Do not mix the pending CRECK rows into conclusions; wait for full D11 audit before drawing a cross-mechanism conclusion.
