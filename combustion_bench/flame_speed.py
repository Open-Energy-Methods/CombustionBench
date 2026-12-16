"""Freely propagating H2-CH4-air flame speed."""
import cantera as ct
import pandas as pd
from .mixtures import make_unburnt
def laminar_flame_speed(h2_vol_pct,phi,T_K,p_bar,width=.03,loglevel=0):
    gas=make_unburnt(h2_vol_pct,phi,T_K,p_bar*1e5)
    flame=ct.FreeFlame(gas,width=width)
    flame.set_refine_criteria(ratio=3,slope=.07,curve=.14)
    flame.transport_model="mixture-averaged"
    flame.solve(loglevel=loglevel,auto=True)
    return float(flame.velocity[0])
def flame_speed_sweep(h2_vol_pct=(0,10,20,30),phi=(.45,.50,.55,.60),T_K=700.,p_bar=(1.,5.)):
    rows=[]
    for p in p_bar:
        for h2 in h2_vol_pct:
            for ph in phi:
                try: s=laminar_flame_speed(float(h2),float(ph),T_K,float(p))
                except Exception as exc:
                    s=float("nan")
                    print(f"FAILED p={p} h2={h2} phi={ph}: {exc}")
                rows.append(dict(h2_vol_pct=h2,phi=ph,T_K=T_K,p_bar=p,s_L_m_s=s))
    return pd.DataFrame(rows)
