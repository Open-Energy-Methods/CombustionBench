"""Plot validated D9 metric CSVs and the archived worst CH3 source-cell profiles."""
import argparse,io,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
LABELS=["GRI30","RMech1","RMech2","CRECK159_first","CRECK159_last"]
DISPLAY=["GRI 3.0","RMech1","RMech2","CRECK first","CRECK last"]
COLORS=["#64748b","#2676a1","#d85b38","#177b63","#6a8f38"]

def plot(analysis,archive,output):
    output.mkdir(parents=True,exist_ok=True)
    s=pd.read_csv(analysis/"species_summary.csv")
    matrix=s.pivot(index="species",columns="mechanism",values="mean_peak_nrmse").loc[:,LABELS]*100
    fig,ax=plt.subplots(figsize=(9.6,6.6),layout="constrained")
    im=ax.imshow(matrix,cmap="YlOrRd",norm=LogNorm(vmin=5,vmax=max(450,float(matrix.max().max()))),aspect="auto")
    ax.set_xticks(range(5),DISPLAY);ax.set_yticks(range(len(matrix)),matrix.index)
    for i in range(len(matrix)):
        for j in range(5):
            x=matrix.iloc[i,j];ax.text(j,i,f"{x:.1f}",ha="center",va="center",fontsize=9,color="white" if x>100 else "#17212d")
    bar=fig.colorbar(im,ax=ax,shrink=.8);bar.set_label("Mean peak-normalized RMSE (%) — log colour scale")
    ax.set_title("Major species are similar; CH₃ separates the mechanisms",loc="left",fontweight="bold",pad=14)
    ax.set_xlabel("Equal profile weighting · five strict conditions · original domain")
    fig.savefig(output/"species_accuracy_heatmap.png",dpi=180);plt.close(fig)
    scores=pd.read_csv(analysis/"strict_profile_scores.csv")
    worst=scores[scores.species=="CH3"].sort_values("peak_normalized_rmse",ascending=False).iloc[0]
    target=worst.case_id
    with zipfile.ZipFile(archive) as z:points=pd.read_csv(io.BytesIO(z.read("matched_points.csv")))
    p=points[(points.case_id==target)&(points.species=="CH3")]
    fig,ax=plt.subplots(figsize=(9.6,5.5),layout="constrained")
    for label,name,color in zip(LABELS,DISPLAY,COLORS,strict=True):
        q=p[p.mechanism==label].sort_values("z_m");ax.plot(q.z_m*1000,q.predicted_X*1e6,"-o",ms=3.0,lw=2,label=name,color=color)
    measured=p[p.mechanism==LABELS[0]].sort_values("z_m")
    ax.scatter(measured.z_m*1000,measured.measured_X*1e6,marker="o",s=55,facecolor="white",edgecolor="#111827",linewidth=1.8,label="Experiment",zorder=10)
    ax.set(xlabel="Height above burner (mm)\nLines connect sampled model predictions; no interpolated measurements.",ylabel="CH₃ mole fraction (ppmv)")
    ax.grid(alpha=.22);ax.spines[["top","right"]].set_visible(False)
    ax.set_title(f"CH₃ discrepancy at {worst.pressure_atm:g} atm, {worst.nominal_h2_pct:g}% H₂, φ = {worst.nominal_phi:g}",loc="left",fontweight="bold",pad=12)
    ax.legend(ncol=1,frameon=False,loc="upper left",bbox_to_anchor=(1.01,1.0))
    fig.savefig(output/"ch3_worst_profile.png",dpi=180);plt.close(fig)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("analysis","archive","output"):p.add_argument("--"+n,type=Path,required=True)
    plot(**vars(p.parse_args()))
