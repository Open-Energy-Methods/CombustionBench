# Complete D5 and D5.1 evidence used by D6

These files archive the actual workflow artifacts and a transparent reanalysis. No new experimental data were generated.

| File | Source | SHA256 of exact archived ZIP |
|---|---|---|
| d5_aggregate_artifact.zip | [D5 artifact 17220423978](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50282693739/artifacts/17220423978) | 6c74578f58f44d52fe741fed9f070ff051c7caa7baf4c94d17e9863bb840be5f |
| d51_aggregate_artifact.zip | [D5.1 artifact 17222030328](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50283767003/artifacts/17222030328) | 5699c26ee18f370d64c5b7d60d87990bfc4496245fcf5985e7c91334fc295164 |

The readable d5/ and d51/ status, summary and metric files were extracted unchanged from the corresponding ZIP. The complete 875-row source-cell matched point table is in the D5 ZIP. The original D5 campaign is incomplete because five GRI conditions failed, despite the five successful anchor jobs. The independent stricter reassessment returned all ten manifests and reproduced the aggregate tables within rtol 1e-10 / atol 1e-13 with identical summary.

The d51/rate_attempts.jsonl and rate_path_summary.csv are derived from the five individual D5.1 job artifacts (17221590980, 17221570197, 17221516540, 17221172969, 17219908548). Each row retains the case ID; the accepted maximum multiplier and successful rollback counts are computed from recorded trial events. All five failed continuation before original rates, and none produced a scored prediction. The evidence distinguishes checkpoint repair success from numerical continuation success.

## Final D4 and D6 results

The completed D4 campaign is archived as `d4_final_aggregate_artifact.zip`, [artifact 17226374274](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50277461133/artifacts/17226374274), SHA256 `7ef30639330fdb24b3b0666d5090cc0f4a9ecb0a149543c1ac04ed395c38eb21`. It returned 21/30 manifests: four passes, sixteen solver failures, one numerical gate failure and nine missing outcomes (cancelled jobs). The readable status and summary are in d4-final/.

The completed [D6 run 50333234359](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50333234359) passed 15 automated tests and returned every target. Its exact aggregate ZIP, [artifact 17243296446](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50333234359/artifacts/17243296446), SHA256 `9f265f2b5687b4cfec0c3272434647b10c1b747173378f46c2b0785bd96d1acf`, is `d6_aggregate_artifact.zip`. Local independent reassessment against the pinned source agreed with the CI aggregate (all 981 matched rows, 69 profile rows and 5 statuses; numerical equality within rtol 1e-10, atol 1e-13, exact summary equality). The aggregate job is correctly non-green because one case failed the unchanged numerical gate.

The five individual D6 artifacts (17242877409, 17243166907, 17243131624, 17243775847, 17241829394) provide the recorded condition inputs and trial histories; d6/condition_attempts.jsonl and condition_path_summary.csv combine/summarize those records. All 25 condition trials succeeded and all five target cases were reached at full kinetic rates; four passed every numerical gate. In the 1 atm, H2=75%, phi=1.2 case H and OH outlet changes were 6.3243% and 5.4222% (original/+50% domains); all fine-grid changes remained under 3%. Do not interpret that entire case as accepted. Across D6, 67/69 profiles passed; CO cleared numerical checks in all five cases, but the rejected case is excluded from any case-level accepted aggregate. The original D5 anchor remains a separate accepted result.
