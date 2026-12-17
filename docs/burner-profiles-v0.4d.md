# v0.4-D1 — measured-profile solver preparation

Status: implementation pending numerical smoke test. Experimental execution blocked on the original Table S1 numerical profiles.

## Source and scientific formulation
Gerasimov et al. (2023), DOI https://doi.org/10.3390/en16227489, Table S1 provides measured temperature and species profiles for 18 burner-stabilized CH4/H2/O2/Ar flames. The article reports pressures 1/3/5 atm, hydrogen fraction 25/50/75%, phi .8/1.2 and burner surface 368 K; mass flux and rounded inlet composition are condition-specific. See the [earlier source audit](experimental-source-audit-v0.4.md). The [supplement link](https://www.mdpi.com/article/10.3390/en16227489/s1) is inaccessible in this session. No actual numerical profile data have been acquired.

Use Cantera BurnerFlame at the reported pressure and mass flux, with explicit measured temperature as a function of height above burner. Set the energy equation disabled and verify that the solution follows the prescribed temperature. See Cantera 3.2 documentation https://cantera.org/3.2/examples/python/onedim/flame_fixed_T.html . No spatial shift, no calibration, no substitution of air for O2/Ar. Temperature is an input, not a predicted observable. A prescribed-temperature model cannot validate heat transfer or energy closure. The original 0D reactor studies remain unchanged.

## Data gate
The normalization contract is in data/benchmarks/burner_profile_schema.md. Require the exact 18-condition design, original supplement bytes and checksum, normalized file hashes, source locators, verified mole-fraction basis, positive pressure/mass flux/temperature, consistent fuel composition, explicit burner anchor, distinct measurement coordinates and CO observations for each case. Reject any species points outside the prescribed temperature domain. A species absent from the mechanism is reported as unsupported, not assigned zero. No experimental campaign is run without the source bundle.

## Predeclared campaign
GRI-Mech 3.0; 18 cases x four configurations: mixture-averaged nominal, mixture-averaged with -40 K / +40 K temperature offsets (fixed burner boundary, ramp over first interval), multicomponent with Soret nominal. 72 planned calculations. These offsets are illustrative bounded input scenarios, not confidence intervals. Fixed domain to the final supplied temperature coordinate, with temperature knots retained and coarse/fine grid checks. Relative mass-flux residual <=1e-4, composition closure <=1e-6, imposed temperature discrepancy <=1 K, and sample-coordinate species grid change <=3% of the larger calculated peak (floor 1e-8). The last criterion is not formal mesh convergence; near-zero species may need absolute tolerance assessment. Report per-species RMSE, MAE, signed bias, measured-peak-normalized RMSE (undefined at near-zero peak), sampled peak value/location and residual at each measured coordinate. No MAPE near zero. Report unsupported and failed cases; require all 72 runs and CO coverage for campaign completion. Domain-outlet sensitivity and the transport-enabled CRECK variant extension remain separate acceptance work.

## Verification and reproduction
```sh
python -m pytest -q -W error tests/test_burner_profiles.py
python scripts/run_burner_profiles.py --dataset data/experiments/gerasimov
```
The dedicated CI runs only the tests, including an explicitly artificial numerical smoke case with no experimental scores. This checks the solver path, not physical accuracy. The measured-data runner is intentionally not invoked by CI until the raw supplement and normalization provenance are available. No experimental results or measured-profile validation claim in this phase.
