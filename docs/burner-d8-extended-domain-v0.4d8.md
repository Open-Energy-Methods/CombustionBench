# D8 — cross-mechanism extended-domain recovery, predeclared protocol

## Motivation and frozen evidence

All five mechanism variants converged at the rich 1 atm, nominal 75% H2, phi=1.2
experimental condition, but all failed the original numerical outlet criterion.
D7 diagnostic H and OH changes for GRI30 at 2–3L fell to 0.0369% and 0.0189%;
the artificial downstream temperature perturbations also passed. Independent
D7/D6 source-cell audit verified the following original rejected profiles:

| Mechanism | H maximum original outlet change | OH maximum original outlet change |
|---|---:|---:|
| GRI30 | 6.3243% | 5.4222% |
| RMech1 | 6.6167% | 5.6014% |
| RMech2 | 3.5585% | passed |
| CRECK159_first | 6.1898% | 5.4892% |
| CRECK159_last | 6.1898% | 5.4891% |

The original case remains rejected under D6/D7. This is not a replacement or
retroactive relaxation of the original validation protocol. D8 defines a separate
extended-domain protocol, targeted at this specific source condition.

The original reference is a derived, exact-source-cell table (1,080 rows, 216
per mechanism, including unsupported species) extracted from the independently
audited D6/D7 archive/isolated artifacts. The registry pins source hashes,
mechanism provenance, exact original isolated ZIP hashes and run/artifact IDs,
and the derived CSV hash. D8 verifies these identities before running.
Other D7 cases still running at protocol creation are not treated as completed.

## Protocol

1. Use full-rate D6 continuation from the common anchor. No rate multipliers.
2. Reproduce 1, 1.25, 1.5L and compute the original grid/outlet gate. Require
   original profile status equality and extra-fine prediction change <=0.1%
   relative to archived profiles at each of the three original domains, using
   the same peak-normalized sup change as D6/D7. This replay tolerance is a
   stricter new provenance/reproducibility check, not a measurement uncertainty.
3. Extend to 2L, 2.5L and 3L by retaining all measured temperature knots and adding
   an unmeasured isothermal downstream region. Also calculate 3L with ±40 K
   downstream ramps at 1–1.25L then constant offsets. Every configuration
   uses all three numerical grids. Temperature perturbations are not
   experimental uncertainty bounds.
4. Require maximum fine-to-extra-fine change across all eight configurations
   <=3%, all extra-fine pairwise differences among 2, 2.5 and 3L <=3%, and the
   extra-fine 3L isothermal-to-offset changes <=3%. Use original-source
   coordinates only. Keep all 24 configurations' source-cell predictions
   in the artifact and recompute criteria independently from those values.
5. Score the canonical 3L **unperturbed** extra-fine prediction, not the best
   fit to experimental observations. Report archived original and extended
   RMSE, bias, peak-normalized RMSE, original-to-3L changes. Unsupported
   species remain unsupported. Five-way profile comparisons require all five
   variants to pass; strict case comparisons additionally require all five
   case gates, including CO. No global mechanism ranking.

Extending the mathematical boundary can change the solution even before the
last measured point. A successful extended gate establishes only numerical
stability under this chosen artificial extension family, not knowledge of
the actual downstream temperature or superiority of a reaction mechanism.
A missing artifact, changed source, non-reproduced original or failed gate
cannot become accepted.

## Run and outputs

Use the GitHub Actions workflow **D8 cross-mechanism extended-domain recovery**.
Five isolated mechanisms, independent aggregation, raw 24-configuration ladder,
per-species metrics, strict and profile-level matched tables. An extended case
may succeed while its original status stays rejected. The D7 final campaign
must be independently audited once all its artifacts are available.
