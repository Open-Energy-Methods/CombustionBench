from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];R=ROOT/"results/hydrogen_experiment";F=ROOT/"figures/hydrogen_experiment";F.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(R/"predictions.csv");assert (d.status=="pass").all()
d=d[d.scenario=="nominal"]
fig,axes=plt.subplots(1,3,figsize=(11,4),sharey=True)
for ax,(h,q) in zip(axes,d.groupby("h2_vol_pct"),strict=True):
    obs=q[q["mode"]=="mixture_averaged"].sort_values("phi")
    ax.scatter(obs.phi,100*obs.measured_speed_m_s,c="black",label="Secondary measurements",zorder=4)
    for mode,g in q.groupby("mode"):
        g=g.sort_values("phi");ax.plot(g.phi,100*g.fine_speed_m_s,"o-",label=mode)
    ax.set(title=f"{h:g}% H2",xlabel="Equivalence ratio")
axes[0].set_ylabel("Burning velocity (cm/s)");axes[-1].legend(fontsize=7)
fig.suptitle("Provisional atmospheric comparison (298 K assumed)");fig.tight_layout();fig.savefig(F/"hydrogen_transport.png",dpi=180);plt.close(fig)
p=pd.read_csv(R/"paired_sensitivity.csv").set_index("experiment_id")*100
ax=p.plot.bar(figsize=(11,5));ax.axhline(0,color="gray",lw=.8);ax.set_ylabel("Paired change in flame speed (%)");ax.set_title("Transport and assumed inlet-condition sensitivity");ax.legend(fontsize=8);ax.figure.tight_layout();ax.figure.savefig(F/"paired_sensitivity.png",dpi=180);plt.close(ax.figure)
