> **Superseded by the full verified D17 evidence:** [25/25 final results](../evidence-v0.4d17/README.md). Historical 17-slot snapshot retained below.

# D17 preliminary verified slots (17/25)

This snapshot is **not the full campaign result**. [Registered workflow](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50523445850) continues with 8 unaccepted/unfinished slots. All 65 regression tests passed and the 17 accepted slots passed independent raw-data reconstruction, worker table replay and both-grid/corner-control gates. Numerical-gate failures: 0. Full CI aggregate verification remains pending.

Primary RMech2 at 5 atm, nominal 25% H2, phi 1.2: all three rates scaled by exp(-0.1) changes CH3 NRMSE from 9.568008 to 9.393924, versus additive-profile NRMSE 9.396386. Actual decrease 1.8194%, additive prediction 1.7937%; extra effect 0.0257 percentage points. The bounded interaction is detectable but does not explain the majority of the discrepancy in this slot.

Across the 17 accepted slots, maximum difference between actual and additive-profile NRMSE was 0.153845% of baseline NRMSE.

| Mechanism / configuration | Accepted slots | Max absolute coupled/additive NRMSE difference (% baseline) |
|---|---:|---:|
| CRECK159_last | 2 | 0.101089 |
| GRI30 | 5 | 0.153845 |
| RMech1 | 5 | 0.141930 |
| RMech2 | 5 | 0.099521 |

Full-scope inference is premature. No fitted or modified mechanisms; prescribed temperature, original transport and native D16 reference axis states; numerical resolution gates, not statistical confidence intervals. The ZIP is the independently reconstructed **preliminary** data, not a complete CI aggregate. Raw artifact IDs and SHA-256 digests are recorded in provenance.json.
