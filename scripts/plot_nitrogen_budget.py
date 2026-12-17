from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];R=ROOT/"results/nitrogen_budget";F=ROOT/"figures/nitrogen_budget";F.mkdir(parents=True,exist_ok=True)
s=pd.read_csv(R/"states.csv");f=pd.read_csv(R/"families.csv")
for case in ("representative_CH4","lean_H2"):
    q=s[(s.case==case)&(s.stage=="quench")]
    for field,label in [("NOx_mol_N_per_kg_primary","NO + NO2 (mol/kg primary)"),("NO2_fraction_of_NOx","NO2 / (NO + NO2)")]:
        fig,ax=plt.subplots(figsize=(7,4.2))
        for (m,u),g in q.groupby(["mechanism","specific_UA_W_per_kg_K"]):
            ax.plot(g.time_ms,g[field],"o-",label=f"{m} | {u/1000:g}")
        ax.set(xlabel="Elapsed time after mixing (ms)",ylabel=label,title=case);ax.legend(fontsize=7,title="Mechanism; kW/(kg K)")
        fig.tight_layout();fig.savefig(F/f"{case}_{field}.png",dpi=160);plt.close(fig)
    q=f[(f.case==case)&(f.stage=="quench")&(f.pool=="NO2")&(f.time_ms==20)&(f.specific_UA_W_per_kg_K==5e5)]
    v=q.pivot(index="family",columns="mechanism",values="net_mol_N_per_kg_primary")
    ax=v.plot.barh(figsize=(8,5));ax.axvline(0,color="gray",lw=.8);ax.set_xlabel("Integrated net NO2 contribution (mol/kg primary)");ax.set_title(case+" | strong cooling, 20 ms")
    ax.figure.tight_layout();ax.figure.savefig(F/f"{case}_NO2_family.png",dpi=160);plt.close(ax.figure)
