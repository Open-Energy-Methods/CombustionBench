"""Compare reference calculations with simplified screening trends."""
import numpy as np
import pandas as pd
from . import thermotwin_screening as tt
from .mixtures import make_unburnt
def tad_shift_vs_h2(phi_values=(.35,.45,.55,.65),h2_vol_pct=30.,T_in_K=700.,p_bar=20.):
    rows=[]
    for phi in phi_values:
        t={}
        for h in (0.,h2_vol_pct):
            g=make_unburnt(h,phi,T_in_K,p_bar*1e5);g.equilibrate("HP");t[h]=g.T
        rows.append(dict(phi=phi,cantera_dT_K=t[h2_vol_pct]-t[0.],thermotwin_dT_K=tt.flame_temperature_model(h2_vol_pct/100,680,1400,1/phi)-tt.flame_temperature_model(0.,680,1400,1/phi)))
    return pd.DataFrame(rows)
def reference_point_check(lam=3.2,T2_K=680.,TIT_K=1400.,p_bar=20.):
    tm=tt.flame_temperature_model(0.,T2_K,TIT_K,lam)
    g=make_unburnt(0.,1/lam,T2_K,p_bar*1e5);g.equilibrate("HP")
    lo,hi=.3,1.
    for _ in range(60):
        mid=.5*(lo+hi);gg=make_unburnt(0.,mid,T2_K,p_bar*1e5);gg.equilibrate("HP")
        if gg.T<tm:lo=mid
        else:hi=mid
    return dict(lambda_ref=lam,phi_ref=1/lam,module_flame_T_K=tm,cantera_Tad_at_phi_ref_K=g.T,phi_where_cantera_matches_module_T=.5*(lo+hi))
def species_ratio_vs_h2(network_df,species="no",tau_pfr_ms=10.,h2=30):
    col=f"{species}_exit_ppmvd15"
    d=network_df[np.isclose(network_df.tau_pfr_ms,tau_pfr_ms)&~network_df.extinguished]
    base=d[d.h2_vol_pct==0].sort_values("T_exit_K");blend=d[d.h2_vol_pct==h2].sort_values("phi")
    t0,ln0=base.T_exit_K.values,np.log(base[col].values);rows=[]
    for _,r in blend.iterrows():
        b=base[np.isclose(base.phi,r.phi)]
        rp=r[col]/b[col].iloc[0] if len(b) else np.nan
        rt=r[col]/float(np.exp(np.interp(r.T_exit_K,t0,ln0))) if t0.min()<=r.T_exit_K<=t0.max() else np.nan
        rows.append(dict(phi=r.phi,T_exit_blend_K=r.T_exit_K,ratio_fixed_phi=rp,ratio_fixed_T=rt))
    out=pd.DataFrame(rows);x=h2/100.
    fn=tt.nox_ppm_model if species=="no" else tt.co_ppm_model
    out["thermotwin_ratio_fixed_phi"]=fn(x,2145.+125.*x)/fn(0.,2145.)
    out["thermotwin_ratio_fixed_T"]=1.+1.2*x if species=="no" else 1.-.35*x
    return out
