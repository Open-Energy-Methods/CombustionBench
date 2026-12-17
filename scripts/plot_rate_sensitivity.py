from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];R=ROOT/"results/rate_sensitivity";F=ROOT/"figures/rate_sensitivity";F.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(R/"sensitivities.csv")
for case in ("representative_CH4","lean_H2"):
    for field in ("CO_mol_per_kg_primary","NO2_mol_per_kg_primary","net_NOx_change"):
        q=d[(d.case==case)&(d.specific_UA_W_per_kg_K==5e5)&(d.time_ms==20)&(d.low_factor==.8)&(d.field==field)]
        p=q.pivot(index="group",columns="mechanism",values="absolute_log_rate_secant")
        ax=p.plot.barh(figsize=(8,5));ax.axvline(0,color="gray",lw=.8);ax.set_xlabel("Absolute inventory secant per ln(rate multiplier)");ax.set_title(case+" | "+field+" | strong cooling, 20 ms")
        ax.figure.tight_layout();ax.figure.savefig(F/f"{case}_{field}.png",dpi=160);plt.close(ax.figure)
