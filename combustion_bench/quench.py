"""Idealised frozen air mixing and finite-rate, constant-pressure parcel cooling.

Independent sensitivity model, not an engine geometry, combustion design,
or validated emissions model. Keep the v0.1 and v0.2-A pipelines unchanged.
"""
import math
import cantera as ct
import numpy as np
from .mixtures import AIR
from .residence_audit import psr_audit
from .reactor_network import _pfr_trace

SPECIES=("CO","NO","NO2")
SAMPLE_MS=(1.,5.,20.)
# Air mass per primary product mass; specific conductance W/(kg mixed gas K).
AIR_RATIOS=(0.,.25,.5)
CONDUCTANCES=(0.,1e5,5e5)

def copy_state(gas):
    g=ct.Solution(gas.source)
    g.TPY=gas.TPY
    return g

def element_vector(gas):
    return np.array([gas.elemental_mass_fraction(e) for e in gas.element_names])

def air_state(gas,T_air_K):
    if not math.isfinite(T_air_K) or T_air_K<=0:
        raise ValueError("Air temperature must be positive and finite")
    a=ct.Solution(gas.source);a.TPX=T_air_K,gas.P,AIR
    return a

def frozen_mix(primary, air_ratio, T_air_K=700.):
    """Instantaneous nonreacting, adiabatic mixing at common pressure.

    All quantities per unit mass of primary products; air_ratio=m_air/m_primary.
    No chemical equilibration is performed during mixing.
    """
    if not math.isfinite(air_ratio) or air_ratio<0:
        raise ValueError("Air mass ratio must be finite and nonnegative")
    a=air_state(primary,T_air_K)
    w=1.+air_ratio
    y=(primary.Y+air_ratio*a.Y)/w
    h=(primary.enthalpy_mass+air_ratio*a.enthalpy_mass)/w
    g=copy_state(primary);g.HPY=h,primary.P,y
    er=float(np.max(np.abs(element_vector(g)*w-element_vector(primary)-air_ratio*element_vector(a))))
    hr=abs(g.enthalpy_mass*w-primary.enthalpy_mass-air_ratio*a.enthalpy_mass)/max(abs(primary.enthalpy_mass),abs(air_ratio*a.enthalpy_mass),1e5)
    sr=float(np.max(np.abs(g.Y*w-primary.Y-air_ratio*a.Y)))
    if max(er,hr,sr)>1e-7: raise RuntimeError("Frozen mixing conservation failure")
    return g,dict(mixed_mass_per_primary_kg=w,mix_element_residual=er,mix_enthalpy_residual_scaled=hr,mix_species_residual=sr)

def pollutant_metrics(gas, mass_per_primary):
    """Wet/dry ppm and mol/kg original products, avoiding dilution confusion."""
    dry=1.-float(gas["H2O"].X[0])
    if not 0<dry<=1: raise RuntimeError("Invalid dry fraction")
    oxygen=100.*float(gas["O2"].X[0])/dry
    out=dict(o2_dry_pct=oxygen,T_K=float(gas.T))
    for sp in SPECIES:
        k=gas.species_index(sp);x=float(gas.X[k]);y=float(gas.Y[k])
        if y < -1e-10: raise RuntimeError("Negative species inventory")
        y=max(0.,y)
        # Cantera MW: kg/kmol. Convert kmol to mol.
        out[sp+"_mol_per_kg_primary"]=1000.*mass_per_primary*y/gas.molecular_weights[k]
        out[sp+"_ppmvd"]=1e6*max(0.,x)/dry
        # Avoid ill-conditioned air-limit correction; report NaN if undefined.
        out[sp+"_ppmvd15"]=out[sp+"_ppmvd"]*5.9/(20.9-oxygen) if oxygen<20.8 else float("nan")
    out["NOx_mol_per_kg_primary"]=out["NO_mol_per_kg_primary"]+out["NO2_mol_per_kg_primary"]
    out["NOx_ppmvd"]=out["NO_ppmvd"]+out["NO2_ppmvd"]
    out["NOx_ppmvd15"]=out["NO_ppmvd15"]+out["NO2_ppmvd15"]
    return out

def primary_state(h2_vol_pct,phi,p_bar,T_in_K=700.,psr_ms=2.,pfr_ms=10.):
    psr,info=psr_audit(h2_vol_pct,phi,psr_ms,"actual_inventory",T_in_K,p_bar)
    if info["extinguished"]: raise RuntimeError("Primary PSR below hot-start criterion")
    _,_,_,_,end=_pfr_trace(psr,pfr_ms*1e-3)
    return copy_state(end)

def cool_parcel(mixed, specific_UA, sample_ms=SAMPLE_MS, T_sink_K=700., n_per_interval=160):
    """Reacting closed gas parcel at constant pressure, linear wall heat loss.

    q_out = (UA/m)*m*(T-T_sink); no specified engine wall geometry.
    Heat is integrated separately by trapezoidal quadrature of the wall flux
    for an independent first-law check. Each sample has its own closure check.
    """
    times=np.asarray(sample_ms,dtype=float)
    if times.ndim!=1 or len(times)==0 or not np.isfinite(times).all() or times[0]<=0 or np.any(np.diff(times)<=0):
        raise ValueError("Samples must be finite, positive and strictly increasing")
    if not math.isfinite(specific_UA) or specific_UA<0 or not math.isfinite(T_sink_K) or T_sink_K<=0 or n_per_interval<20:
        raise ValueError("Invalid cooling inputs")
    g=copy_state(mixed);r=ct.IdealGasConstPressureReactor(g,energy="on",clone=False)
    r.volume=1e-4
    m0=float(r.mass);h0=float(r.phase.enthalpy_mass);e0=element_vector(r.phase);p0=float(r.phase.P)
    sink=copy_state(mixed);sink.TP=T_sink_K,p0
    bath=ct.Reservoir(sink,clone=False)
    wall=ct.Wall(r,bath,A=1.,U=specific_UA*m0)
    net=ct.ReactorNet([r]);net.rtol=1e-9;net.atol=1e-15
    prev_t=0.;prev_flux=float(wall.heat_rate)/m0;Q=0.;rows=[]
    for end in times:
        for t in np.linspace(prev_t,float(end)*1e-3,n_per_interval+1)[1:]:
            net.advance(float(t));flux=float(wall.heat_rate)/m0
            Q+=.5*(prev_flux+flux)*(t-prev_t)
            prev_t=float(t);prev_flux=flux
        p=r.phase;dm=abs(float(r.mass)-m0)/m0
        de=float(np.max(np.abs(element_vector(p)-e0)))
        dp=abs(p.P-p0)/p0
        dh=float(p.enthalpy_mass)-h0
        energy=abs(dh+Q)/max(abs(dh),abs(Q),1e5)
        if max(dm,de,dp)>1e-6 or energy>5e-4:
            raise RuntimeError(f"Parcel closure failure: mass={dm:g}, elements={de:g}, pressure={dp:g}, energy={energy:g}")
        rows.append((float(end),copy_state(p),dict(heat_removed_J_per_kg_mixed=Q,enthalpy_change_J_per_kg_mixed=dh,energy_residual_scaled=energy,mass_residual=dm,element_residual=de,pressure_residual=dp)))
    return rows

def study_case(primary,air_ratio,specific_UA,sample_ms=SAMPLE_MS,T_air_K=700.,T_sink_K=700.,n_per_interval=160):
    mixed,mix_info=frozen_mix(primary,air_ratio,T_air_K)
    mass=1.+air_ratio
    p0=pollutant_metrics(primary,1.)
    p1=pollutant_metrics(mixed,mass)
    out=[]
    for time,g,closure in cool_parcel(mixed,specific_UA,sample_ms,T_sink_K,n_per_interval):
        p2=pollutant_metrics(g,mass)
        row=dict(air_mass_per_primary=air_ratio,specific_UA_W_per_kg_K=specific_UA,quench_ms=time,T_air_K=T_air_K,T_sink_K=T_sink_K,**mix_info,**closure)
        for label,vals in (("primary",p0),("mixed",p1),("exit",p2)):
            row.update({label+"_"+k:v for k,v in vals.items()})
        for sp in ("CO","NO","NO2","NOx"):
            key=sp+"_mol_per_kg_primary"
            row[sp+"_chemical_delta_mol_per_kg_primary"]=p2[key]-p1[key]
            row[sp+"_mix_delta_mol_per_kg_primary"]=p1[key]-p0[key]
        row["CO_chemical_retained_fraction"]=p2["CO_mol_per_kg_primary"]/p1["CO_mol_per_kg_primary"] if p1["CO_mol_per_kg_primary"]>1e-15 else float("nan")
        out.append(row)
    return out
