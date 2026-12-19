# D19 — verified finite native methyl-pair pathway removal

**Accepted: 20/20 donor-condition slots.** [GitHub Actions run 50550582560](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50550582560), implementation `2d699b5200f2a6f876556146b02473fbea379180`. 22/22 jobs successful; 74 hosted tests passed. 1,520 new raw flame states (880 factorial, 640 repeated-path/recovery); 120 exact D18 donor-axis states and 10 unchanged RMech2 baseline states reused. No RMech2 interventions, no rate fitting, no baseline mechanism edits.

The two target families are A = exact 2CH3 association to C2H6; B = all other exact two-CH3 channels. Rate multipliers: 1, exp(-0.1), 0.5, 0.25, 0. Two fixed grids; all 500 donor-condition vertices on each grid, with original profiles and directional-rate budgets.

## Results: pre-registered rich 5-atm, 25% H2, phi 1.2 case

RMS gap closure relative to the unchanged RMech2 profile at the same experimental cells. Positive means closer to RMech2; not improvement against experiment. NRMSE normalized by measured peak.

| Donor | A removed | B removed | A+B removed | Measured CH3 NRMSE baseline → A+B |
|---|---:|---:|---:|---:|
| GRI30 | 10.55% | -1.40% | 18.16% | 2.263 → 3.652 |
| RMech1 | 23.34% | -0.66% | 30.31% | 2.192 → 4.792 |
| CRECK159 first | 17.71% | -0.30% | 22.61% | 1.952 → 4.019 |
| CRECK159 last | 17.68% | -0.30% | 22.55% | 1.958 → 4.019 |

Unchanged RMech2 rich-case CH3 NRMSE 9.568. Across all 20 slots: A removal closes 0.24–23.34% of the donor-to-reduced gap (20/20 positive); B removal moves away in all 20 (−8.57% to −0.30%); joint removal closes −0.094% to 30.31% (19/20 positive), and worsens measured CH3 NRMSE in 19/20. Joint removal does not reproduce the RMech2 profile. Finite CH3 A/B interaction at the double-zero vertex is resolved in all 20; 318/320 interior non-axis vertices pass the registered numerical resolution screen. These are finite residuals relative to an anchored additive concentration profile, not sensitivity derivatives or uncertainty intervals. CRECK first/last share chemistry and are not independent kinetic models.

## Verification

All 20 numerical, source closure, fixed-grid, rate-budget, axis replay and alternate-path/recovery gates pass. Maximum profile fine/extra discrepancy 0.015269 (limit 0.03); maximum required rate-budget grid discrepancy 0.003977 (limit 0.05); maximum sampled control discrepancy 0.00077261 (limit 0.001); maximum source closure 3.13e-15 (limit 1e-9); max mass residual 4.87e-13; composition residual 7.76e-12; imposed-temperature residual 4.55e-13 K. Exact artifact digest and raw member hashes recorded in provenance. Independent reconstruction of the hosted tables uses pinned D18 inputs and full D19 raw arrays, not new independent flame solves.

The aggregate ZIP contains the complete 10 tables (including matched CH3 points, interactions, other measured-species profiles, family budgets, and fixed/native comparison). Raw arrays remain in the pinned GitHub Actions artifacts. For retention, download them before GitHub expiry; the archive carries file hashes, not all raw arrays.

## Limits / next study

This is native donor removal at prescribed burner temperature and fixed mass flux; not a reciprocal augmentation of RMech2, not deletion of C2 species, and not a prediction of freely propagating flame or thermal response. It supports a partial role of two-methyl association but leaves most of the reduced-profile discrepancy unexplained. No fitted or recommended rate follows. The next preflight should assess a donor-consistent, elementally balanced species/reaction closure for the missing network, distinguish existing-species channels from those requiring new thermo/transport data, and verify any candidate without overwriting the baseline mechanism.
