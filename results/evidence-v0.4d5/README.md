# D4 partial evidence used to predeclare D5

Source [D4 workflow](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50277461133), commit c666a210a1dd79d6a43d7983c0906ed070113686. This snapshot was taken before the campaign completed. It is not the final D4 aggregate.

- `d4_completed_job_log_snapshot.json`: returned status lines from the eight completed pilot jobs at the start of D5, including original job identifiers.
- `d4_anchor_profile_snapshot.csv`: selected, unmodified numerical and accuracy columns from the three available anchor artifact profile tables (GRI artifact 17216978289, CRECK first 17217702476, CRECK last 17217924198). 36 profile rows in total. Original source identities and per-cell evidence remain in the workflow artifacts. Numeric CSV formatting is normalized by pandas.

The snapshot is used only to identify the convergence and grid recovery targets. Neither D4 nor D5 is declared completed or scientifically validated from this partial evidence.
