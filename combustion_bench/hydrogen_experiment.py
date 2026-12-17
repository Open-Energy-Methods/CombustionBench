"""Provisional secondary-source H2/CH4 flame-speed and transport assessment."""
import csv, math
from pathlib import Path
import numpy as np
import cantera as ct
from .mixtures import make_unburnt
from .experimental_flame import _quality

MODES={"mixture_averaged":("mixture-averaged",False),"multicomponent":("multicomponent",False),"multicomponent_soret":("multicomponent",True)}
SCENARIOS={"nominal":(298.,101325.),"pressure_1bar":(298.,100000.),"temperature_300K":(300.,101325.)}

def read_observations(path):
    with Path(path).open(newline="") as f:raw=list(csv.DictReader(f))
    out=[]
    for r in raw:
        h,phi,v=(float(r[k]) for k in ("h2_vol_pct","phi","measured_speed_cm_s"))
        if not all(math.isfinite(x) for x in (h,phi,v)) or not 0<h<100 or not 0<phi<2 or not 0<v<300:
            raise ValueError("Invalid secondary-source condition or velocity")
        out.append(dict(experiment_id=r["experiment_id"],h2_vol_pct=h,phi=phi,measured_speed_cm_s=v,measured_speed_m_s=v/100.))
    expected={(h,p) for h in (30.,50.,67.) for p in (.8,1.,1.2)}
    if len(out)!=9 or len({r["experiment_id"] for r in out})!=9 or {(r["h2_vol_pct"],r["phi"]) for r in out}!=expected:
        raise ValueError("Expected complete nine-row secondary table")
    return out

def solve_transport(row,mode,scenario="nominal",*,expanded=False):
    if mode not in MODES or scenario not in SCENARIOS:raise ValueError("Unknown study configuration")
    T,p=SCENARIOS[scenario];model,soret=MODES[mode]
    def fresh(width):
        gas=make_unburnt(row["h2_vol_pct"],row["phi"],T,p)
        flame=ct.FreeFlame(gas,width=width)
        flame.transport_model="mixture-averaged"
        flame.set_refine_criteria(ratio=3.,slope=.07,curve=.14)
        flame.solve(loglevel=0,auto=True)
        flame.transport_model=model
        flame.soret_enabled=soret
        flame.solve(loglevel=0,auto=False)
        return flame,gas
    f,g=fresh(.04)
    coarse=_quality(f,g)
    f.set_refine_criteria(ratio=2.5,slope=.035,curve=.07)
    f.solve(loglevel=0,auto=False)
    fine=_quality(f,g)
    d=abs(fine["speed_m_s"]-coarse["speed_m_s"])/fine["speed_m_s"]
    z=dict(T_unburned_K=T,pressure_Pa=p,mode=mode,scenario=scenario,transport_model=f.transport_model,soret_enabled=bool(f.soret_enabled),grid_refinement_relative_delta=d,grid_gate=bool(d<=.03),**{"coarse_"+k:v for k,v in coarse.items()},**{"fine_"+k:v for k,v in fine.items()})
    if z["transport_model"]!=model or z["soret_enabled"]!=soret:raise RuntimeError("Transport setting mismatch")
    if expanded:
        f2,g2=fresh(max(.08,2*fine["domain_width_m"]))
        f2.set_refine_criteria(ratio=2.5,slope=.035,curve=.07)
        f2.solve(loglevel=0,auto=False)
        wide=_quality(f2,g2);delta=abs(wide["speed_m_s"]-fine["speed_m_s"])/fine["speed_m_s"]
        z.update(domain_relative_delta=delta,domain_gate=bool(delta<=.02),**{"wide_"+k:v for k,v in wide.items()})
    return z

def paired_shift(reference,changed):
    if not all(math.isfinite(x) and x>0 for x in (reference,changed)):raise ValueError("Invalid speed")
    return (changed-reference)/reference
