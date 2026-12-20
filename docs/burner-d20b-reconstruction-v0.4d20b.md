# D20b — exact-source, factorial RMech2 reconstruction

## Question

D19 donor removal accounted for only part of the RMech2 CH3 discrepancy, and D20a identified residual absent-species activity. D20b tests separate contributions of **missing donor modules** and **shared reaction definition differences**. This is a diagnostic counterfactual, not a new calibrated mechanism or a claimed improved reduced model. D20a's hosted replay completed successfully (run 50555691595).

Inputs: published RMech1 (30 declared species, 70 reactions) and RMech2 (19 declared species, 31 reactions, notwithstanding the article's 21-species description). Original author-supplied files remain byte-for-byte unchanged, CC BY 4.0, DOI 10.3390/en16227489; see the mechanism directory's source notice. Pin exact source bytes, D20a archive, source-cell normalized hashes, and the 10 D18 native anchors.

## Topological registration

All 31 reduced canonical stoichiometric signatures match distinct donor entries; 11 matching source blocks differ. The exact RMech1 nonshared entries are partitioned exhaustively (zero-based original donor indices in the JSON registry):

| Module | Donor-only entries | Species needed beyond RMech2 |
|---|---:|---|
| Core | 12 | none as explicit reaction participants |
| Methyl-peroxy | 5 | CH3O2, CH3O2H |
| C2/excited-species network | 22 | C2H6, C2H5, C2H4, C2H3, C2H2, HCCO, CH, CH2(S) |

The third group includes all incident donor channels, including downstream C2 conversion and its coupled CH/CH2(S) connections, not an isolated methyl association reaction. It cannot isolate C2 association from all other chemistry in that module. CH3OH occurs in the donor species roster but has no incident reaction; retain it as an inactive spectator for exact donor equivalence. All original thermo and transport entries, rate-law types, third-body data, pressure-dependent rates and duplicate entries are used without edits. The expanded template retains original reduced efficiencies on shared reactions for the reduced-common branch (so newly introduced colliders have the original reaction's default efficiency), and exact donor efficiencies for the donor-common branch.

Build two 30-species, 70-entry ephemeral CHEMKIN templates in original RMech1 order. For shared signatures, branch R uses exact reduced source blocks (line endings normalized) and branch D uses donor blocks. For nonshared entries, both templates use exact donor blocks. Strict conversion and independent element/charge balance, species thermo/transport and input reaction equivalence checks are required. Probe the common kinetic laws at 1/3/5 atm and 368/800/1500/2200 K at a fixed common inlet composition; this is a rate-law comparison only, not a native flame reaction-rate comparison.

## Registered factorial and controls

For each of five D18/D19 cases, on both unchanged RMech2 native grids, solve all eight binary core/peroxy/C2-module combinations in each common-rate branch. All 31 shared entries have multiplier unity. Nonshared entries have factor zero or one at endpoints. Preserve both directions of reversible rates in the multiplier, and exact zero forward/reverse when disabled. This gives 16 factorial vertices per condition/grid. The reduced-common initial 000 replays exact RMech2 with dormant extra species; the donor-common initial 111 replays the full RMech1 at the reduced grid, seeded by interpolation of pinned native RMech1 state. Cross-grid donor replay is compared at exact common measured cells, not by assuming grids match.

One cycle covers all eight vertices and returns to the anchor. A distinct activation/deactivation order then reaches the opposite corner and restores the anchor. Gradual factors .25/.5/.75/1 along each single-axis edge (or descending from one); no adaptive grid, no fitted coefficients, no unregistered fallback. 57 registered solved states per branch/grid including intermediate states: 10 branch-condition slots × 2 grids × 57 = 1,140 new flame states (160 distinct primary vertices; 980 intermediate/repeated states). Store all raw arrays plus exact per-stage factors/previous state identities. Repeated path checks probe continuation dependence but do not prove global branch uniqueness.

## Acceptance and interpretation

Prescribed-temperature, fixed mass flux and native boundaries, mixture-averaged transport, no Soret, energy disabled. Independently reconstruct all 70 CH3 directional reaction rates against the separate gas source terms from raw files, gate 1e-9; exact disabled rates; mass residual <=1e-4, composition <=1e-6, imposed temperature <=1 K, inactive species max X <=1e-8. Fine/extra sampled profiles <=3% for active measured species; integrated CH3 budgets (all, shared, core, peroxy, C2/excited) <=5% of largest integrated absolute directional activity in the original domain and measured CH3 window. Reduced identity replay <=0.1%; donor replay on different grid <=3%; repeated matched/native CH3 profiles and rate-budget control <=0.1%. Preserve failed slots and keep workflow red if any is not accepted. The fixed-grid choice intentionally uses the reduced baseline's grids; if donor/extension grid gates fail, the conclusion is numerical inadmissibility on those grids, not chemistry failure.

Score exact source-cell profiles, C2 species only as active-network scores when present; explicitly distinguish dormant/unavailable pathways. Output measured-peak NRMSE, signed bias, absolute CH3 budgets, gap closure towards unchanged native RMech1 relative to native RMech2, and paired common-rate branch contrasts at all eight module combinations. No rate fit, no empirical adjustment, no intervention to baseline files. A movement toward donor is not automatically an improvement against experimental measurements. Do not rank optimized rates or infer freely propagating/thermal response.
