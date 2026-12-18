# D4 partial evidence used to predeclare D5

Source [D4 workflow](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50277461133), commit c666a210a1dd79d6a43d7983c0906ed070113686. This snapshot was taken before the campaign completed. It is not the final D4 aggregate.

- `d4_completed_job_log_snapshot.json`: returned status lines from the eight completed pilot jobs at the start of D5, including original job identifiers.
- `d4_anchor_profile_snapshot.csv`: selected, unmodified numerical and accuracy columns from the three available anchor artifact profile tables (GRI artifact 17216978289, CRECK first 17217702476, CRECK last 17217924198). 36 profile rows in total. Original source identities and per-cell evidence remain in the workflow artifacts. Numeric CSV formatting is normalized by pandas.

The snapshot is used only to identify the convergence and grid recovery targets. Neither D4 nor D5 is declared completed or scientifically validated from this partial evidence.

## First D5 measured outcome

The [D5 anchor job](https://github.com/Open-Energy-Methods/CombustionBench/actions/runs/50282693739/job/155093144660) passed all 12 supported measured species on the 3x3 ladder in 22.49 s. Four files prefixed `d5_anchor_` were copied unchanged from artifact 17218814242. H2O2 max fine-to-extra-fine grid change across the three domains is 1.5342%; its max extra-fine pairwise outlet change is 0.1442%. Legacy 3.0209% and 3.1325% changes are retained. The other D5 slots are not implied to have passed.

Original D5 recovery jobs for G2023_P1_H75_PHI12, G2023_P3_H50_PHI08 and G2023_P3_H50_PHI12 exposed a software issue: Cantera's internal steady-state cache was empty after a failed fixed-grid solve. They are retained as failures, not treated as physical or kinetic predictions. The targeted D5.1 revision uses explicit copies of the active unstrained burner solution fields and a fresh solver on rollback.
