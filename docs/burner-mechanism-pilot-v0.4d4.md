# v0.4-D4 — author-reduced mechanisms and matched experimental pilot

## Source acceptance and existing numerical evidence

Original Table S1 and its 3475 normalized observations are pinned in D3. The revised D3 solver artificial numerical verification passed all 13 tests in [50186139168](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50186139168). The actual [18-case GRI campaign 50186138962](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50186138962) finished incomplete: all 72 statuses and 18 case manifests returned (64 solver failures, three numerical gate failures and five passes). Completed jobs include repeated Cantera 500-timestep failures, plus numerical domain/grid rejections. E.g., G2023_P1_H25_PHI08 passed the -40 K configuration but rejected nominal, +40 K and Soret under the unchanged gates. No broad measured-profile validation claim is made.

The four source files supplied with Gerasimov et al. (2023), DOI [10.3390/en16227489](https://doi.org/10.3390/en16227489), are stored byte-for-byte in [data/mechanisms/gerasimov2023](../data/mechanisms/gerasimov2023). The source RMech1 declares 30 species/70 reaction lines; RMech2 declares 19/31 rather than the paper's stated 21/31. Preserve this discrepancy; neither mechanism is altered to match the prose. Both shared thermo and transport files have 30 unique records, and all required records exist. For RMech2 the eleven unused transport rows are omitted, with remaining exact record bytes intact. Strict conversion and sampled thermochemistry, transport, reaction-count, species-identity and elemental-balance checks must precede use. Conversion warnings block preflight pending review. RMech2 omits C2H2, C2H4 and C2H6 measured in the rich cases: unsupported profiles are explicit, not zeros. On the full D3 dataset, these account for 230 of 3475 observations.

## Pilot protocol

To avoid repeating an unproven numerical path over a large matrix, start with six condition-balanced cases; covers two cases at each pressure, each H2 fraction twice, and both equivalence ratios at every pressure. Selection is based on the stated operating-condition design, not species errors or D3 success.

| Pressure (atm) | Lean phi=0.8 H2% | Rich phi=1.2 H2% |
|---:|---:|---:|
| 1 | 25 | 75 |
| 3 | 50 | 50 |
| 5 | 75 | 25 |

5 mechanism labels: GRI30, CRECK159 first, CRECK159 last, RMech1, RMech2. CRECK variants reuse audited pinned transport selection; neither policy is author-certified. First compare nominal mixture-averaged (no Soret) at 30 slots, 60 original/extended domain solves, each with the same coarse/fine refinement as D3. Soret and temperature sensitivities remain later work, as does extending these five mechanisms to all 18 cases. No pressure extrapolation or new thermo/kinetic coefficients.

## Addressing actual convergence failures

The D4 pilot uses a different, explicitly versioned initialization protocol on all five mechanisms (not just previous failures). Seed species via a blend of inlet and TP-equilibrated composition at the maximum imposed temperature, with monotonic progress based only on measured temperature, not species. Seed velocity from density and specified mass flux. First solve on fixed grid with moderate nonlinear tolerances and increased 800-step limit, then tighten and refine. A direct Cantera error permits a separate fresh initialization with in-memory uniform reaction-rate continuation (0.05, 0.2, 0.5, 1.0); every multiplier must be restored to exactly one before final coarse and fine snapshots. No new rates enter the source files or scored model. Original temperature coordinates, burner temperature, mass flux, pressure, composition, transport, 25% outlet extension and all D3 numerical gates remain unchanged. The continuation is an initialization strategy, not an assurance of unique solution branch; branch sensitivity needs additional independent checks if the pilot establishes a viable path.

Each job saves mechanism checksums, source manifest, solver version, status and per-profile/per-point evidence. Unsupported species stay explicit. Numerical error or timeout is an incomplete slot, not a bad physical prediction. The aggregate reports all 30 slots even with missing evidence. Five-way species comparisons require the exact same measured case, species, source cell identifiers and values and a numerical pass for that profile in **all five** mechanisms. Partial coverage is labeled; no outcome-based selection of overall winner and no pooling different supported species. Numerical passes do not constitute engineering emissions validation.

## Reproduction

```sh
python scripts/normalize_gerasimov.py --source data/experiments/gerasimov/Table_S1.xlsx --output results/gerasimov_source
python scripts/prepare_gerasimov_mechanisms.py --mechanism RMech1 --output results/rmech1_preflight
python -m pytest -q -W error tests/test_burner_mechanism_comparison.py tests/test_gerasimov_source.py
python scripts/run_burner_mechanism_pilot.py --dataset results/gerasimov_source --mechanism RMech1 --case-id G2023_P1_H25_PHI08 --preflight results/rmech1_preflight --output results/RMech1__G2023_P1_H25_PHI08
```

## Verification and current outcome

The [D4 workflow](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50277461133) on commit `c666a210a1dd79d6a43d7983c0906ed070113686` passed all five source/seed/nominal smoke checks; both independent reduced-source conversions passed strict preflight using Cantera 3.2.0 (12 pressure/temperature states apiece, zero elemental stoichiometric residual, no Cantera load/probe warnings). Actual nominal experimental cases are running; there is no completed numerical pilot or mechanism ranking yet. [Archived CI evidence](../results/evidence-v0.4d4/README.md) includes the D3 aggregate summary and both D4 preflight manifests recovered from their job logs. The original D3 campaign remains preserved and unchanged.
