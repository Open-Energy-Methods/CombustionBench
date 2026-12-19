# D13 radical-pool factorial evidence

Campaign run [50480954016](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50480954016), source commit `ccad736dd877afe4c64d49db61b96f8cd685727f`. Full regression verification: 49 passed. The 20 registered donor/condition pairs (40 fine/extra grids) completed, all pass an independent audit of downloaded artifacts, with zero missing pairs and zero numerical failures. There were 718,400 local chemistry/state evaluations (64 per union-grid point, no new flame solves), with 46,080 integrated vertices, 44,640 anchored interactions and 7,200 Shapley records. D12 raw state members are hash-pinned; baseline mechanisms/rates unchanged.

## Primary finding
Measured CH3 spatial window at 5 atm, nominal 25% hydrogen and equivalence ratio 1.2. Symmetric average of donor and RMech2 fixed-state kinetic attributions, in 10^-3 kmol m^-2 s^-1:

| Donor | H | O | OH | CH3 | Other | D12 state term |
|---|---:|---:|---:|---:|---:|---:|
| GRI30 | -0.976 | -0.030 | -0.578 | -6.882 | +4.788 | -3.679 |
| RMech1 | -2.077 | +0.008 | -1.810 | -9.384 | +7.932 | -5.331 |
| CRECK159 first | -2.043 | -0.012 | -1.698 | -9.975 | +8.089 | -5.640 |
| CRECK159 last | -2.039 | -0.012 | -1.686 | -9.968 | +8.066 | -5.639 |

CH3 is the largest absolute and negative contribution in all 20 measured-window cases, with negative total state effect in 20/20. Other mixture is positive in 17/20 (all eight rich cases); the counterbalancing contribution is especially pronounced at the primary rich 5-atm condition. This result is an attribution of a fixed-state rate term, not a causal explanation for the observed or modeled CH3 concentration.

### Nonlinearity
Anchored aggregate interaction contrast, same units:
| Donor | First-order sum | Second-order sum | Third-order sum |
|---|---:|---:|---:|
| GRI30 | -2.358 | -1.313 | -0.008 |
| RMech1 | +0.621 | -5.935 | -0.017 |
| CRECK159 first | +0.048 | -5.668 | -0.020 |
| CRECK159 last | +0.013 | -5.633 | -0.019 |

The summed pairwise term exceeds summed first-order effect in absolute magnitude in 5/20 measured-window cases, including all three RMech1/CRECK primary comparisons. The most negative single interaction in each primary comparison is H+other (approximately -1.779, -4.546, -4.764, -4.750); OH+other is the next strongest negative contribution (-0.835, -3.474, -3.400, -3.377 respectively). H+CH3 and OH+CH3 are positive at the primary condition. Pairwise contrasts are donor-anchored and can cancel; comparing sums does not measure variance or establish causality.

## Numerical acceptance
- Maximum fine-to-extra change over all targets, integrated vertices, contrasts and Shapley values: 0.8211% (5% gate).
- Max D12 pointwise endpoint replay: 1.38e-15 scaled; integrated CH3 state replay: 5.78e-16 scaled; Shapley/Möbius closure: 5.35e-16.
- Max target intrinsic closure 1.68e-15; elemental source closure 7.51e-16; all-species gross/net closure 2.12e-15.
- Minimum feasible hybrid AR mole fraction 0.734142; maximum AR displacement from donor 0.006133; maximum mole-fraction closure error 6.67e-16.
- Independent audit: on the local pandas version the default floating CSV parser changes already printed source-state values by a few last bits, magnifying the near-zero normalized replay diagnostic. The bundled `independent_audit.patch` sets round-trip parsing for prior and per-case CSVs; no numerical acceptance gate or comparison tolerance changes. Apply to a disposable checkout of the source commit to reproduce the independent audit; no raw scientific data edited.

## Limits and next research step
Shapley shares and interactions are conditional on five specific grouping choices and AR closure. The hybrid mixtures are neither element-composition-preserving nor self-consistent flame solutions; their chemical source production conserves elements, which is not the same as fixing mixture elemental inventories. The remaining species group combines stable species and other radicals, and its attribution is not independently identifying particular reactions or concentrations. D14 should partition other into major reactant/product and minor-species groups and resolve H/OH-by-other couplings with a registered nested factorial or conditional decomposition at the same pinned states; retain exact reconstruction of D13 endpoints and report closure/grouping dependence.

## Archive contents
Exact completed CI aggregate ZIP, compact status/summary/numerical tables and provenance with all twenty raw artifact/member identities plus aggregate hash. All six locally regenerated CSV tables agree with the completed CI aggregate at rtol 1e-10 and atol 1e-15 with round-trip CSV parsing; summary JSON matches exactly.
