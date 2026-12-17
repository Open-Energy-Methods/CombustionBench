from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];R=ROOT/"results/mechanism_compare";F=ROOT/"figures/mechanism_compare";F.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(R/"sweep.csv")
for pressure in (5.,20.):
    q=d[(d.p_bar==pressure)&(d.phi_primary==.55)&(d.air_mass_per_primary==.25)&(d.h2_vol_pct==30.)]
    for k,label in [("exit_CO_mol_per_kg_primary","CO (mol/kg primary)"),("exit_NOx_mol_per_kg_primary","NO + NO2 (mol/kg primary)"),("exit_T_K","Temperature (K)")]:
        fig,ax=plt.subplots(figsize=(7,4.2))
        for (m,u),g in q.groupby(["mechanism","specific_UA_W_per_kg_K"]):
            ax.plot(g.quench_ms,g[k],"o-",label=f"{m}, {u/1000:g}")
        if k!="exit_T_K":ax.set_yscale("log")
        ax.set(xlabel="Elapsed time (ms)",ylabel=label,title=f"{pressure:g} bar | 30 vol% H2 | phi=.55 | air=.25")
        ax.legend(title="Mechanism; kW/(kg K)",fontsize=7)
        fig.tight_layout();fig.savefig(F/f"{k}_{pressure:g}bar.png",dpi=160);plt.close(fig)
