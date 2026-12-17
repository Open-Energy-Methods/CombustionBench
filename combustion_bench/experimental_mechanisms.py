"""Matched freely propagating flame calculations for two kinetic mechanisms."""
import math
import cantera as ct
from .mixtures import make_unburnt
from .experimental_flame import _quality
MODES={"mixture_averaged":("mixture-averaged",False),"multicomponent_soret":("multicomponent",True)}
GU_ANCHORS=(3,21,22,39,40,57)

def select_gu(rows):
    out=[r for r in rows if r["source_row"] in GU_ANCHORS]
    if len(out)!=len(GU_ANCHORS) or {r["source_row"] for r in out}!=set(GU_ANCHORS):
        raise ValueError("Missing or duplicate Gu predeclared anchor rows")
    return out

def solve(row,mechanism,mode):
    if mode not in MODES:raise ValueError("Unknown transport mode")
    model,soret=MODES[mode]
    g=make_unburnt(row["h2_vol_pct"],row["phi"],row["T_unburned_K"],row["pressure_Pa"],mech=mechanism)
    f=ct.FreeFlame(g,width=.04)
    f.transport_model="mixture-averaged"
    f.set_refine_criteria(ratio=3.,slope=.07,curve=.14)
    f.solve(loglevel=0,auto=True)
    if mode!="mixture_averaged":
        f.transport_model=model;f.soret_enabled=soret;f.solve(loglevel=0,auto=False)
    coarse=_quality(f,g)
    f.set_refine_criteria(ratio=2.5,slope=.035,curve=.07)
    f.solve(loglevel=0,auto=False)
    fine=_quality(f,g)
    delta=abs(fine["speed_m_s"]-coarse["speed_m_s"])/fine["speed_m_s"]
    if f.transport_model!=model or bool(f.soret_enabled)!=soret:raise RuntimeError("Transport configuration drift")
    return dict(transport_model=f.transport_model,soret_enabled=bool(f.soret_enabled),grid_delta=delta,grid_gate=bool(delta<=.03),**{"coarse_"+k:v for k,v in coarse.items()},**{"fine_"+k:v for k,v in fine.items()})
