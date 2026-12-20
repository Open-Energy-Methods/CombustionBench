# D20a — structural closure screening (local raw audit complete)

Input: [verified D19 evidence](../evidence-v0.4d19/README.md), pinned D18 inputs, D19 double-zero states; five conditions, four donor configurations. No new flame solves or mechanism edits. The script screened 80 donor native arrays (20 slots × two states × two grids), five reduced baseline species/roster inputs, and reproduced the D19 all-CH3 budgets; 6,890 reaction-state rows and 340 existing-participant signature-state rows. Four local unit tests passed.

## Reaction roster inventory

| Donor | CH3 reaction entries | Shared signature | Missing, existing participants | Missing, requires new species |
|---|---:|---:|---:|---:|
| GRI30 | 56 | 12 | 8 | 36 |
| RMech1 | 21 | 12 | 2 | 7 |
| CRECK first | 306 | 12 | 12 | 282 |
| CRECK last | 306 | 12 | 12 | 282 |

RMech2: 19 species and 12 CH3 reaction entries. Shared stoichiometric signature is not kinetic equivalence. CRECK first and last share chemistry; 282 new-species entries correspond to 258 distinct signatures in each CRECK variant.

## Primary rich case: after both methyl-pair families are disabled

Share of total donor CH3 absolute directional activity in the measured CH3 window:

| Donor | Shared signature | Missing, existing participants | Missing, requires new species |
|---|---:|---:|---:|
| GRI30 | 87.01% | 2.06% | 10.94% |
| RMech1 | 76.72% | 0.11% | 23.17% |
| CRECK first | 73.57% | 0.27% | 26.15% |
| CRECK last | 73.58% | 0.27% | 26.15% |

Two missing canonical reaction signatures have all explicit participants in RMech2 and are present in all three donor chemistries: CH3 + O2 ⇌ CH3O + O and CH4 + HO2 ⇌ CH3 + H2O2 (orientation differs across mechanisms). These are topology candidates, not recommended rate insertions. Their absolute contributions in the donor states are generally small; the former's net direction is condition-dependent, so its presence cannot be called a universal CH3 sink. The residual absent-new-species activity motivates a broader closed-network audit; the majority of donor activity remains in shared-signature reactions whose rates and environments may differ. Fractions are not a decomposition of the CH3 profile discrepancy and cannot predict a counterfactual reduced-flame response.

See [D20a method and D20b plan](../../docs/burner-d20a-reduced-methyl-closure-v0.4d20a.md). Full detailed CSVs and summary are in the ZIP. Reproduction command (after downloading the prior pinned raw artifacts to the two directories):
```bash
python scripts/inspect_reduced_methyl_closure.py \
  --registry data/benchmarks/d19_methyl_pair_removal_identity.json \
  --evidence results/evidence-v0.4d19 \
  --d18raw d18_raw --d19raw d19_raw --output results/d20a-replay
python -m unittest discover -s tests -p test_inspect_reduced_methyl_closure.py
```

Hosted [D20a replay](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50555691595) passed. The next registered [D20b exact-source reconstruction](../../docs/burner-d20b-reconstruction-v0.4d20b.md) separates shared rate definitions from donor-only modules.
