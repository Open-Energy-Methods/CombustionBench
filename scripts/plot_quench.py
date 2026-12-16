from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];F=ROOT/"figures"/"quench";F.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(ROOT/"results/quench/quench_sweep.csv")
for p in (5.,20.):
    q=d[(d.p_bar==p)&(d.phi_primary==.55)&(d.h2_vol_pct==0)&(d.air_mass_per_primary==.25)]
    for field,label,stem in [("exit_T_K","Temperature (K)","temperature"),("exit_CO_mol_per_kg_primary","CO (mol/kg primary products)","co_inventory"),("exit_NOx_mol_per_kg_primary","NO + NO2 (mol/kg primary products)","nox_inventory")]:
        fig,ax=plt.subplots(figsize=(7,4.2))
        for u,g in q.groupby("specific_UA_W_per_kg_K"):
            ax.plot(g.quench_ms,g[field],"o-",label=f"{u/1000:g} kW/(kg K)")
        ax.set(xlabel="Parcel evolution time (ms)",ylabel=label,title=f"{p:g} bar | CH4 | primary phi=0.55 | air mass ratio 0.25")
        ax.legend(title="Specific conductance");fig.tight_layout();fig.savefig(F/f"{stem}_{p:g}bar.png",dpi=160);plt.close(fig)
