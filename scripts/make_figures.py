from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];R=ROOT/"results";F=ROOT/"figures";F.mkdir(exist_ok=True)
def plot(d,x,y,group,name,log=False):
    fig,ax=plt.subplots()
    for k,g in d.groupby(group):
        g=g.sort_values(x);ax.plot(g[x],g[y],"o-",label=str(k))
    if log:ax.set_yscale("log")
    ax.set(xlabel=x,ylabel=y);ax.legend(title=group);fig.tight_layout();fig.savefig(F/(name+".png"),dpi=170);plt.close(fig)
plot(pd.read_csv(R/"equilibrium.csv"),"phi","T_ad_K","h2_vol_pct","equilibrium")
d=pd.read_csv(R/"reactor_network.csv");d=d[(d.tau_pfr_ms==10)&~d.extinguished]
plot(d,"T_exit_K","no_exit_ppmvd15","h2_vol_pct","network_NO",True)
plot(d,"T_exit_K","co_exit_ppmvd15","h2_vol_pct","network_CO",True)
plot(pd.read_csv(R/"lean_blowout.csv"),"h2_vol_pct","phi_lean_blowout","tau_psr_ms","extinction")
for b,g in pd.read_csv(R/"flame_speed.csv").groupby("p_bar"):
    plot(g,"phi","s_L_m_s","h2_vol_pct",f"flame_speed_{b:g}bar")
