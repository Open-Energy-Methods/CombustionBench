# Complete D5 and D5.1 evidence used by D6

These files archive the actual workflow artifacts and a transparent reanalysis. No new experimental data were generated.

| File | Source | SHA256 of exact archived ZIP |
|---|---|---|
| d5_aggregate_artifact.zip | [D5 artifact 17220423978](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50282693739/artifacts/17220423978) | 6c74578f58f44d52fe741fed9f070ff051c7caa7baf4c94d17e9863bb840be5f |
| d51_aggregate_artifact.zip | [D5.1 artifact 17222030328](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50283767003/artifacts/17222030328) | 5699c26ee18f370d64c5b7d60d87990bfc4496245fcf5985e7c91334fc295164 |

The readable d5/ and d51/ status, summary and metric files were extracted unchanged from the corresponding ZIP. The complete 875-row source-cell matched point table is in the D5 ZIP. The original D5 campaign is incomplete because five GRI conditions failed, despite the five successful anchor jobs. The independent stricter reassessment returned all ten manifests and reproduced the aggregate tables within rtol 1e-10 / atol 1e-13 with identical summary.

The d51/rate_attempts.jsonl and rate_path_summary.csv are derived from the five individual D5.1 job artifacts (17221590980, 17221570197, 17221516540, 17221172969, 17219908548). Each row retains the case ID; the accepted maximum multiplier and successful rollback counts are computed from recorded trial events. All five failed continuation before original rates, and none produced a scored prediction. The evidence distinguishes checkpoint repair success from numerical continuation success.
