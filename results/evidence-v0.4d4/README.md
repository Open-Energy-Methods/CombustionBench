# D3 campaign and D4 preflight evidence

These JSON objects were extracted from the corresponding GitHub Actions job logs, preserving the reported fields and values (JSON formatting normalized). This is an evidence snapshot, **not** a substitute for the full per-point/case artifacts or a claim that the D4 experimental campaign finished.

| File | Workflow job | Interpretation |
|---|---|---|
| d3_aggregate_summary.json | [D3 aggregate](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50186138962/job/154785019221) | Complete status accounting; failed overall numerical acceptance |
| RMech1_preflight_manifest.json | [D4 RMech1 preflight](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50277461133/job/155074898028) | Strict conversion and sampled checks passed |
| RMech2_preflight_manifest.json | [D4 RMech2 preflight](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50277461133/job/155074898119) | Strict conversion and sampled checks passed |

[D4 verification](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50277461133/job/155074897743) reported `5 passed in 4.21s`. Generated YAML digests identify the particular CI conversions and are not assumed reproducible across generation timestamps. The original upstream input SHA256 hashes are the source identity.

D3 CO profile summaries use the reported eligible subsets (only two cases per configuration) and must not be interpreted as a full-campaign accuracy estimate. D4's matched experimental pilot was not complete at snapshot time.
