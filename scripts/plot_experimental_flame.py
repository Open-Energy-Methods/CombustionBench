from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];R=ROOT/"results/experimental_flame";F=ROOT/"figures/experimental_flame";F.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(R/"predictions.csv")
d=d[d.status=="pass"]
if len(d)==0:raise RuntimeError("No accepted cases to plot")
fig,ax=plt.subplots(figsize=(6,5))
for p,g in d.groupby("pressure_atm"):
    ax.scatter(g.measured_speed_m_s,g.fine_speed_m_s,label=f"{p:g} atm")
lo=min(d.measured_speed_m_s.min(),d.fine_speed_m_s.min());hi=max(d.measured_speed_m_s.max(),d.fine_speed_m_s.max());ax.plot([lo,hi],[lo,hi],"--",color="gray")
ax.set(xlabel="Measured unstretched burning velocity (m/s)",ylabel="GRI-Mech prediction (m/s)",title="Gu et al. (2000), methane-air — matched conditions");ax.legend();fig.tight_layout();fig.savefig(F/"parity.png",dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(7,4.5))
for p,g in d.groupby("pressure_atm"):ax.scatter(g.T_unburned_K,g.relative_error_pct,label=f"{p:g} atm")
ax.axhline(0,color="gray",ls="--");ax.set(xlabel="Unburned temperature (K)",ylabel="Signed relative error (%)",title="External flame-speed residuals");ax.legend();fig.tight_layout();fig.savefig(F/"residuals.png",dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(7,4.5));ax.scatter(d.source_row,100*d.grid_refinement_relative_delta,label="Grid refinement")
a=d[d.domain_check_requested]
if "domain_relative_delta" in a:ax.scatter(a.source_row,100*a.domain_relative_delta,label="Wider domain",marker="x")
ax.axhline(3.,ls="--",color="gray",label="Grid gate");ax.axhline(2.,ls=":",color="gray",label="Domain gate");ax.set(xlabel="Original workbook row",ylabel="Relative speed change (%)",title="Numerical consistency audit");ax.legend();fig.tight_layout();fig.savefig(F/"numerical_consistency.png",dpi=180);plt.close(fig)
