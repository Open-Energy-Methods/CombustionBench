# D14: hierarchical attribution of the D13 remaining-mixture coupling

D13 established that the largest negative donor-anchored pair contrasts at the primary rich 5-atm condition are H+other and OH+other, while the D13 symmetric Shapley share of the whole other group is positive. D14 asks which changes inside other contribute to these opposing effects. It deliberately keeps the D13 top-level grouping fixed, so the resulting finer attribution must reconstruct D13 rather than replacing it with a new ten-player Shapley game.

## Frozen protocol

Use the identical 20 accepted D12/D13 pair/condition comparisons and both union grids. Temperature and pressure remain pinned; all chemical mechanisms and reaction multipliers remain unchanged. Exact-name common species only. The D13 radical groups are H, O, OH, CH3. Partition the D13 other group into six disjoint pools: CH4, H2, O2, H2O, COx (CO+CO2), minor (all remaining non-AR common species). Argon continues to close the mole fractions; no clipping or fitting. Masks use index r*64+c, with r a 4-bit radical mask, c a 6-bit child mask. 1,024 compositions at every spatial node for each chemistry. The 32 D13 coarse vertex compositions occur exactly at c=0 and c=63 for every r. The primary condition remains G2023_P5_H25_PHI12. The CH3 gross production/destruction and net source are retained at every point; all-species chemical and elemental source closure is evaluated at every state (raw per-vertex maximum records retained). D14 does not recalculate other radical source attributions.

## Hierarchical attribution

For a fixed outer radical coalition r let f_r(c) be the integrated CH3 source for the child mask c. Compute six conditional child Shapley shares using all 64 vertices, and independently from Möbius shares. These six contributions sum to f_r(full)-f_r(empty). The hierarchical (Owen) child contribution is the average of these shares weighted by the original five-player Shapley probability that r is the coalition before other: |r|!(4-|r|)!/5!. Thus the six hierarchical shares sum exactly to the original D13 other share, while the four original radical shares are unchanged as top-level players. This is intentionally distinct from the ordinary ten-player Shapley value.

To split each donor-anchored D13 radical+other interaction, subtract conditional child shares at r=empty from those at r={radical}. The six differences reconstruct the original anchored pair contrast exactly. A negative share identifies the signed contribution of the child pool to the negative pair contrast, conditional on the endpoints and AR closure. It does not imply a causal effect on measured concentrations. Also retain all 16 conditional Shapley vectors for each chemistry and source direction.

## Acceptance

- Registered D12 and D13 provenance, source/mechanism identities and artifact member digests required. No substitute state on missing input. All 32 parent composition boundary states replay within 1e-12 absolute mole fraction; D13 pointwise CH3 creation/destruction/net replay <=1e-8 scaled by per-model maximum gross parent source.
- For both grids and scopes, exact conditional Shapley sums, independent Möbius shares, nested other reconstruction and all four radical+other pair reconstructions close <=1e-9 of gross scale. Extra grid integrated nested/interaction sums must reconstruct the archived D13 tables within 1e-8 gross scale.
- Fine-extra maximum change across every integrated vertex, conditional share, nested share and pair split <=5% of maximum integrated CH3 gross source across both grids and all vertices, per chemistry and scope. Intrinsic gross/net and element source closure <=1e-9. Read archived floats with round-trip precision. Only accepted cases enter comparisons; preserve missing and numerical failures distinctly.
- Report all 20 pairs, exact raw rates and manifest identities, local independently regenerated aggregate reconciliation, all six children in symmetric net CH3 source and gross tables.

## Scope

This split preserves the original D13 grouping weights. It is not a new unconditional ten-player game, a physical element-preserving mixing path, or a perturbation of a solved flame. COx is a combined product group by design; minor includes species outside the six explicitly listed molecules, including radicals and N2. Rates are in kmol/m^3/s before spatial integration and kmol/m^2/s after integration. AR variation affects third-body chemistry, and all results remain dependent on the selected endpoint compositions and grouping. No experimental improvement is asserted.
