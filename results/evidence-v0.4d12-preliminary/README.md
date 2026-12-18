# D12 independently audited interim evidence (19 of 20 comparisons)
[Physical workflow run 50409021310](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50409021310), implementation commit 02024e29145d8f8e6e51010b81876d383ccb8dde. All 43 CI verification tests passed, including a real Cantera equal-state control. 19 D12 native-state/raw-rate comparisons were downloaded and independently audited; all pass. The sole uncompleted pair at snapshot time is CRECK159_last G2023_P3_H50_PHI12. It is not a scientific/numerical failure and is excluded pending the final artifact. All 19 used hash-pinned D11 donor baselines. All four primary-condition pairs passed. The full independently recomputed tables ZIP includes family and evaluation records, plus status, summary and numerical gates. Raw artifact IDs and SHA-256 values are in provenance.json.

## Primary-condition outcome
5 atm, nominal 25% H2, phi 1.2; measured CH3 window. Reported net integrated source differences (RMech2 minus donor) in 10^-3 kmol m^-2 s^-1:

| Donor | Reaction-model term | Composition-state term | Projection correction | Native net gap |
|---|---:|---:|---:|---:|
| GRI30 | 4.075 | -3.679 | -0.361 | 0.03509 |
| RMech1 | 5.943 | -5.331 | -0.574 | 0.038 |
| CRECK159 first | 6.215 | -5.640 | -0.535 | 0.040 |
| CRECK159 last | 6.216 | -5.639 | -0.537 | 0.040 |

Reaction-model differences evaluated on common projected composition are large, with offsetting state differences and projection corrections. For RMech1 versus RMech2, the shared CH4+H, CH4+OH and CH4+O abstraction families have zero reaction-model term at the tested common states, although their native source differences are nonzero. The absent methyl-to-ethane family makes a positive native gap contribution, but the equal-projected-state reaction-model term for that family is largely offset by the composition-state term. In both CRECK comparisons the H and O abstraction contributions are also dominated by state. This is a source decomposition, not a causal explanation for concentration or experimental error. Omitted species may have important kinetic effects despite small omitted mole fraction; projection correction is separately visible. No mechanism modifications or fits were performed.

Maximum relative fine-to-extra decomposition change 0.723%, native D10 budget replay change 0.00984%, intrinsic closure error 2.33e-15, decomposition residual 1.50e-16 scaled; maximum donor omitted mole fraction 0.391%, reduced omitted fraction below numerical roundoff in all verified comparisons; maximum native/common temperature difference essentially roundoff. No accepted case triggered the registered projection-attention flag. All 19 accepted pairs passed these gates. The final cross-condition report will require the twentieth pair and CI aggregate.
