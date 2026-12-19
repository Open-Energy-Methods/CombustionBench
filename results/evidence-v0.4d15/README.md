# D15 verified reaction-family-resolved methane coupling
Protocol: [D15](../../docs/burner-d15-family-nested-attribution-v0.4d15.md).
Source commit: `8b51a8196a3e0489b53464914f2c185aff28cfff`.
Workflow: [50484807206](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50484807206).

## Numerical acceptance
- 57 regression tests passed; all 20 registered comparisons passed on both integration scopes and all 40 fine/extra grids.
- 22,988,800 kinetic-state evaluations; 1024 compositions, 2 chemistries, 21–282 orientation-neutral CH3 families per pair.
- Maximum normalized fine-extra difference 0.0020479649731001 (0.2047965%; gate 5%).
- Maximum D14 pointwise replay 1.255405e-15, D12 projected family endpoint replay 1.297671e-15, D14 integrated vertex replay 1.021208e-15, D14 archive conditional/nested/pair replay 8.095481e-16, independent family allocation closure 4.802618e-16. Gross/net family closure 1.042780e-15 (all gross-scaled).
- Independent aggregate reconstitution from the exact per-case raw artifacts and pinned D12/D14 input artifacts, not just reading worker summaries.

## Rich primary condition
G2023_P5_H25_PHI12, measured CH3 window, symmetric chemistry mean, methane child, signed share of total net nested contribution:

| Donor | CH4+H | CH4+OH | CH4+O | Other combined |
|---|---:|---:|---:|---:|
| GRI30 | 51.6213% | 42.0447% | 6.2328% | 0.1012% |
| RMech1 | 48.7853% | 45.8936% | 5.2487% | 0.0724% |
| CRECK159 first | 49.8330% | 45.2600% | 4.7726% | 0.1343% |
| CRECK159 last | 49.8782% | 45.2237% | 4.7633% | 0.1348% |

All 20 cases: the direct CH4+H family carries 100.0314–100.8882% of the signed methane-child H/other interaction, and direct CH4+OH carries 99.99998–100.03925% of the analogous OH/other interaction. Contributions may be signed and cancel; ratios exceeding 100% are not activity shares. For GRI30 lean (1 atm, 25% H2, phi 0.8), the methane child is only +1.32702e-7 kmol/m²/s net: OH abstraction +2.39284e-6 and O abstraction −2.14599e-6 cancel substantially; the largest absolute minor-child family is CH3+HO2 ⇌ CH3O+OH (−5.224965e-5 kmol/m²/s). GRI30 lean methane net is negative for the two other lean conditions whereas the other donors' methane net is positive. Do not extrapolate rich fractional contributions to these lean cases.

## Evidence scope
See the exact aggregate artifact ZIP for the complete family and bucket tables, and provenance.json for pinned raw artifact identities and content hashes. All integrated vertices are stored in the separate raw grid artifacts. Pointwise interior family values are streamed into integrals, not stored individually; complete pointwise totals and projected family boundaries are retained. The orientation-neutral family signature does not establish kinetic equivalence or reaction direction. Fixed-state attribution uses the pre-existing AR compensation convention and does not imply a causal concentration response. No new flame solves, rate fitting, or mechanism changes.
