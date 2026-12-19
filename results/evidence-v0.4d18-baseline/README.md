> The D18 native perturbation campaign is now complete: [full verified evidence](../evidence-v0.4d18/README.md). Historical baseline reanalysis retained below.

# D18 preliminary baseline partition — no D18 perturbation results

This is a new disjoint stoichiometric regrouping of exact, previously accepted D10 native raw rate arrays on both grids. All 25 D10 ZIP digests are validated against the original archive; all per-reaction creation/destruction/net integrals match D10. D16 native roster and D17 final evidence are pinned. The 600 rows include absent groups and non-intervened remainder, not inferred rates. Reproduce using scripts/summarize_methyl_sink_baseline.py after retrieving the pinned D10 and D16 raw artifacts.

Primary rich condition, measured CH3 window: signed net methyl creation/removal divided by total absolute directional activity, %.

| Family | GRI30 | RMech1 | CRECK first | CRECK last | RMech2 |
|---|---:|---:|---:|---:|---:|
| CH3+O | -3.283 | -4.484 | -3.563 | -3.541 | -1.693 |
| CH3+OH | -3.227 | -2.406 | -4.456 | -4.439 | -2.689 |
| CH3+O2 | -0.346 | -0.411 | -0.457 | -0.457 | -1.338 |
| CH3+HO2 | -4.275 | -1.242 | -1.385 | -1.384 | -2.369 |
| CH3+H_assoc | -8.240 | -8.225 | -7.644 | -7.628 | -5.955 |
| 2CH3_assoc_C2H6 | -6.783 | -9.017 | -8.535 | -8.544 | absent |
| 2CH3_other | +0.597 | +0.292 | +0.159 | +0.157 | absent |

Gross activity and signed net contributions differ. For example, CH3+O2 activity is about 11.3–11.4% for RMech1 and CRECK despite low net consumption, and the other 2CH3 group is net producing in this condition. These numerical budgets motivate testing native sensitivity; they are **not** causal attribution of RMech2 error, an estimate of missing rates, or validated mechanism corrections. Full D18 native perturbation campaign is a separate deliverable.
