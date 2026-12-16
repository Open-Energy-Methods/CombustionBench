"""Adiabatic equilibrium sweep."""
import numpy as np
import pandas as pd
from .mixtures import make_unburnt, ppmvd_at_ref_o2, o2_dry_pct
def equilibrium_sweep(h2_vol_pct=(0,10,20,30), phi=np.arange(.35,.651,.025), T_in_K=700., p_bar=20.):
    rows=[]
    for h2 in h2_vol_pct:
        for ph in phi:
            g=make_unburnt(float(h2),float(ph),T_in_K,p_bar*1e5)
            g.equilibrate("HP")
            rows.append(dict(h2_vol_pct=h2,phi=round(float(ph),4),T_in_K=T_in_K,p_bar=p_bar,T_ad_K=g.T,o2_dry_pct=o2_dry_pct(g),co_eq_ppmvd15=ppmvd_at_ref_o2(g,"CO"),no_eq_ppmvd15=ppmvd_at_ref_o2(g,"NO")))
    return pd.DataFrame(rows)
