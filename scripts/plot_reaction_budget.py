from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];R=ROOT/"results/reaction_budget";F=ROOT/"figures/reaction_budget";F.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(R/"time_trace.csv");q=pd.read_csv(R/"snapshots.csv")
for case in ("representative_CH4","lean_H2"):
    for field,label,log in [("CO_mol_per_kg_primary","CO (mol/kg primary)",True),("OH_mole_fraction","OH mole fraction",True),("NO2_mol_per_kg_primary","NO2 (mol/kg primary)",True),("T_K","Temperature (K)",False)]:
        fig,ax=plt.subplots(figsize=(7,4.2))
        for u,g in d[d.case==case].groupby("specific_UA_W_per_kg_K"):
            ax.plot(g.time_ms,g[field],label=f"{u/1000:g} kW/(kg K)")
            if field=="CO_mol_per_kg_primary":
                z=q[(q.case==case)&(q.specific_UA_W_per_kg_K==u)]
                ax.scatter(z.time_ms,z.CO_equilibrium_mol_per_kg_primary,s=14,marker="x")
        if log:ax.set_yscale("log")
        ax.set(xlabel="Time after dilution (ms)",ylabel=label,title=case+" — "+field);ax.legend()
        if field=="CO_mol_per_kg_primary":ax.text(.98,.04,"×: fixed-T,P equilibrium reference",ha="right",transform=ax.transAxes,fontsize=8)
        fig.tight_layout();fig.savefig(F/f"{case}_{field}.png",dpi=160);plt.close(fig)
