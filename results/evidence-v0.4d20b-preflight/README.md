> D20b is now complete, 10/10 accepted: [full independently verified reconstruction](../evidence-v0.4d20b/README.md). Historical preflight retained below.

# D20b — verified source/kinetic preflight (simulation campaign pending)

Implementation commit `f68f7d9becc9546e90f78b148c72ffdf57491297`; [GitHub Actions run 50558738348](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50558738348); verify job 156004125190 succeeded, **34 tests passed**, Cantera 3.2.0. Downloaded preflight artifact ID 17338620673 and verified GitHub SHA-256 `60452b84dc179f9e71fa8d9902307fbc0179ac44953a635e155640e94ea7a1bb`. The unmodified artifact ZIP contains the two strict generated templates, native conversions and source identity/probe manifests. The author-supplied source remains unchanged. Both templates declare 30 species and 70 reaction entries, all original thermo/transport data and exact selected source reaction blocks; max stoichiometric element and charge residuals both zero, 12 thermodynamic/transport probe states passed per template.

## Common rate definition differences

31 common stoichiometric signatures; 11 differing shared source blocks. At 1, 3 and 5 atm and 368, 800, 1500 and 2200 K, the fixed common inlet composition probe compares forward and reverse rate constants for each of the 31 common reactions: 744 rows, not flame measurements. At 5 atm and 1500 K, donor/reduced forward rate constant ratios include 3.8433 for CH3 + O ⇌ CH2O + H, 2.0 for CH3 + HO2 ⇌ CH3O + OH, 0.5 for CH3 + HO2 ⇌ CH4 + O2, and 1.7233 for CH3 + OH ⇌ CH2OH + H (PLOG). These are native law probes with identical T/P and inlet mixture, not contributions to the measured flame discrepancy or fixed universal multipliers.

All ten pinned prior native slots (20 fine/extra states) were checked locally against the registry. Six source/protocol tests passed locally, followed by 34 hosted tests and successful preflight. There are ten branch-condition jobs registered, 1,140 new flame states and an independent raw aggregate gate. **No D20b flame results are accepted by this preflight.** See [registered campaign](../../docs/burner-d20b-reconstruction-v0.4d20b.md).
