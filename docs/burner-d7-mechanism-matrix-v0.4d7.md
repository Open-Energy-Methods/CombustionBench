# D7 — matched mechanism matrix and outlet sensitivity

D6 reached the true operating-condition endpoints for all five previously
unconverged GRI flames; four passed the original 3% grid/outlet gates.
At G2023_P1_H75_PHI12 the H and OH outlet comparisons were 6.3243% and
5.4222%, respectively. This remains a rejected case; a convergence
diagnostic cannot retroactively replace the original gate.

## Registered study

- Reuse the D6 full-rate path from the common measured anchor for all
  four alternative mechanism labels across the same five target conditions.
  All reaction multipliers stay at unity. Intermediate conditions are
  numerical seeds, not measurements.
- Retain the 3x3 ladder: original, 1.25L and 1.5L domains; three grid levels.
  Evaluate only original source coordinates, no spatial extrapolation.
- Independently examine the rich 1 atm GRI case using 1, 1.25, 1.5, 2,
  2.5 and 3L domains at constant terminal measured temperature, plus 3L
  cases with artificial downstream temperature ramps to ±40 K from that
  terminal value. Preserve original measured knots exactly. Report the
  maximum extra-fine outlet change, pairwise 2–3L change, fine-grid change
  and terminal-temperature perturbation sensitivity. Artificial extensions
  are numerical boundary diagnostics, not measured temperatures.
- The 30-slot matrix combines five archived D5 anchor results, five D6
  GRI targets, and twenty new D7 alternative targets, with explicit origins.
  D5 and D6 archives are pinned by SHA256, and new measurements and chemistry
  sources must match the pinned inputs and Cantera version.
  Generated YAML hashes are recorded per run; the canonical comparison
  identity for externally converted mechanisms is the original source and
  selected transport bytes, policy, counts and converter version.
- Profile-level five-way comparisons require all five profiles to pass on
  identical measured cells. A distinct strict case table additionally
  requires all five case statuses to pass. Unsupported species stay
  unsupported (not zero). No overall ranking across unmatched evidence.

## Evidence status

Baseline-only aggregation verifies 30 registered slots, 9 accepted and
1 rejected archived slots, 20 pending; 12 five-way anchor profiles and
175 measured cells per mechanism. These are **not new D7 simulations**.
The new workflow runs the remaining slots in isolated jobs and publishes
the original status/attempts/profile and matched point evidence, plus
the outlet diagnostic and two separate comparison tables. Missing or
inadmissible results cannot enter either accuracy table.

Run `D7 matched mechanism matrix and outlet diagnostic` via GitHub Actions.
