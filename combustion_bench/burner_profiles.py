"""Prescribed-temperature burner-flame assessment, not temperature prediction."""
import csv,hashlib,json,math
from pathlib import Path
import numpy as np
import cantera as ct

DOI="10.3390/en16227489"
SPECIES=("CH4","H2","O2","AR")
EXPECTED={(p,h,phi) for p in (1.,3.,5.) for h in (25.,50.,75.) for phi in (.8,1.2)}
MODES={"mixture_averaged":("mixture-averaged",False),"multicomponent_soret":("multicomponent",True)}
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def verified_file(root,name,digest):
    p=(root/name).resolve()
    if not p.is_relative_to(root.resolve()) or not p.is_file():raise ValueError(f"Missing or unsafe source file: {name}")
    if sha(p)!=digest:raise ValueError(f"SHA256 mismatch: {name}")
    return p

def read_csv(path,columns):
    with path.open(newline="") as stream:
        r=csv.DictReader(stream)
        if tuple(r.fieldnames or ())!=tuple(columns):raise ValueError(f"Unexpected schema: {path.name}")
        rows=list(r)
    if not rows or any(None in r or any(v is None or not v.strip() for v in r.values()) for r in rows):raise ValueError(f"Empty or incomplete rows: {path.name}")
    return rows

CASE_COLUMNS=("case_id","pressure_atm","nominal_h2_pct","nominal_phi","mass_flux_g_cm2_s","burner_T_K","x_CH4","x_H2","x_O2","x_AR","source_locator")
TEMP_COLUMNS=("case_id","hab_mm","T_K","source_locator")
OBS_COLUMNS=("case_id","hab_mm","species","mole_fraction","source_locator")

def finite(*v):
    if not all(math.isfinite(x) for x in v):raise ValueError("Nonfinite numeric input")
def load_dataset(root):
    root=Path(root);manifest=json.loads((root/"manifest.json").read_text())
    if manifest.get("source_kind")!="measured" or manifest.get("doi")!=DOI or manifest.get("table")!="S1":raise ValueError("Original measured Table S1 required")
    if manifest.get("species_basis")!="wet_mole_fraction" or manifest.get("coordinate_basis")!="height_above_burner_mm":raise ValueError("Unresolved measurement basis")
    if not isinstance(manifest.get("normalization_notes"),str) or not manifest["normalization_notes"].strip():raise ValueError("Source normalization provenance required")
    verified_file(root,manifest["raw_file"],manifest["raw_sha256"])
    inputs={k:verified_file(root,k,manifest["normalized_sha256"][k]) for k in ("cases.csv","temperature.csv","species.csv")}
    cases={};conditions=set()
    for r in read_csv(inputs["cases.csv"],CASE_COLUMNS):
        cid=r["case_id"];p,h,phi,mdot,T=(float(r[k]) for k in ("pressure_atm","nominal_h2_pct","nominal_phi","mass_flux_g_cm2_s","burner_T_K"))
        x={k:float(r["x_"+k]) for k in SPECIES}
        finite(p,h,phi,mdot,T,*x.values())
        if cid in cases or (p,h,phi) in conditions or (p,h,phi) not in EXPECTED or mdot<=0 or T!=368. or any(v<=0 for v in x.values()):raise ValueError("Invalid or duplicate operating condition")
        total=sum(x.values())
        if abs(total-1.)>.005:raise ValueError("Inlet mole fractions do not sum to one within rounding gate")
        actual_phi=(2*x["CH4"]+.5*x["H2"])/x["O2"];actual_h=100*x["H2"]/(x["CH4"]+x["H2"])
        if abs(actual_phi-phi)>.03 or abs(actual_h-h)>1. or abs(x["AR"]/total-.75)>.005:raise ValueError("Inlet composition inconsistent with reported design")
        cases[cid]=dict(case_id=cid,pressure_Pa=p*101325.,mdot_kg_m2_s=10*mdot,burner_T_K=T,composition={k:v/total for k,v in x.items()},source_composition=x,composition_sum=total,actual_phi=actual_phi,actual_h2_pct=actual_h,nominal_phi=phi,nominal_h2_pct=h,source_locator=r["source_locator"])
        conditions.add((p,h,phi))
    if conditions!=EXPECTED:raise ValueError("Full 18-condition source design required")
    temp={k:[] for k in cases};obs={k:[] for k in cases}
    for r in read_csv(inputs["temperature.csv"],TEMP_COLUMNS):
        z,T=float(r["hab_mm"])*.001,float(r["T_K"]);finite(z,T)
        if r["case_id"] not in cases or z<0 or T<=0:raise ValueError("Invalid temperature row")
        temp[r["case_id"]].append((z,T,r["source_locator"]))
    for r in read_csv(inputs["species.csv"],OBS_COLUMNS):
        z,v=float(r["hab_mm"])*.001,float(r["mole_fraction"]);finite(z,v)
        if r["case_id"] not in cases or z<0 or not 0<=v<=1:raise ValueError("Invalid species row")
        obs[r["case_id"]].append(dict(z_m=z,species=r["species"],measured_X=v,source_locator=r["source_locator"]))
    for cid,c in cases.items():
        t=sorted(temp[cid]);z=np.array([r[0] for r in t]);T=np.array([r[1] for r in t])
        validate_profile(z,T,c["burner_T_K"])
        o=obs[cid]
        if len({(r["species"],r["z_m"]) for r in o})!=len(o) or not any(r["species"]=="CO" for r in o):raise ValueError("Duplicate observation or missing CO")
        if any(r["z_m"]>z[-1] for r in o):raise ValueError("Species point outside prescribed temperature domain")
        c.update(z_m=z,T_K=T,temperature_source_locators=[r[2] for r in t],observations=o)
    return manifest,list(cases.values())

def validate_profile(z,T,anchor):
    z=np.asarray(z);T=np.asarray(T)
    if z.ndim!=1 or z.shape!=T.shape or len(z)<3 or not np.isfinite(z).all() or not np.isfinite(T).all() or z[0]!=0 or np.any(np.diff(z)<=0) or np.any(T<=0) or abs(T[0]-anchor)>1e-6:
        raise ValueError("Require strictly increasing HAB, explicit burner-temperature anchor and positive T")

def shifted_temperature(z,T,offset):
    validate_profile(z,T,T[0])
    if offset not in (-40.,0.,40.):raise ValueError("Use prescribed temperature sensitivity offsets")
    # Keep known burner boundary fixed; ramp over first profile interval.
    out=np.asarray(T,dtype=float)+offset*np.minimum(np.asarray(z)/z[1],1.)
    if np.any(out<=0):raise ValueError("Invalid offset temperature")
    return out

def snapshot(flame,gas,z,T,mdot):
    grid=np.array(flame.grid);X=np.array(flame.X);Y=np.array(flame.Y);vel=np.array(flame.velocity);density=np.array(flame.density)
    if not all(np.isfinite(v).all() for v in (grid,X,Y,vel,density,flame.T)):raise RuntimeError("Nonfinite burner solution")
    if abs(grid[0])>1e-12 or abs(grid[-1]-z[-1])>1e-10:raise RuntimeError("Unexpected domain change")
    flux=float(np.max(abs(density*vel-mdot))/mdot)
    closure=float(max(np.max(abs(Y.sum(axis=0)-1.)),np.max(abs(X.sum(axis=0)-1.))))
    t_error=float(np.max(abs(np.asarray(flame.T)-np.interp(grid,z,T))))
    if flux>1e-4 or closure>1e-6 or np.min(Y)<-1e-8 or t_error>1.0 or flame.energy_enabled:
        raise RuntimeError(f"Numerical gate failed: mass flux={flux}, composition={closure}, fixed temperature={t_error}")
    return dict(grid_m=grid,T_K=np.array(flame.T),X=X,species_names=list(gas.species_names),mass_flux_residual=flux,composition_residual=closure,fixed_temperature_residual_K=t_error,grid_points=len(grid))

def solve(case,mode="mixture_averaged",offset=0.,mechanism="gri30.yaml"):
    if mode not in MODES:raise ValueError("Unknown transport mode")
    z=np.asarray(case["z_m"]);T=shifted_temperature(z,np.asarray(case["T_K"]),offset)
    validate_profile(z,T,case["burner_T_K"])
    gas=ct.Solution(mechanism);gas.TPX=case["burner_T_K"],case["pressure_Pa"],case["composition"]
    # Preserve the measured coordinate origin and every prescribed temperature knot.
    grid=np.unique(np.r_[np.linspace(0,z[-1],31),z])
    f=ct.BurnerFlame(gas,grid=grid);f.burner.mdot=case["mdot_kg_m2_s"]
    f.set_initial_guess()
    f.flame.set_fixed_temp_profile(z/z[-1],T);f.energy_enabled=False
    f.transport_model="mixture-averaged"
    f.set_refine_criteria(ratio=3.,slope=.1,curve=.2,prune=0.)
    f.solve(loglevel=0,auto=False)
    model,soret=MODES[mode]
    if mode!="mixture_averaged":
        f.transport_model=model;f.soret_enabled=soret;f.solve(loglevel=0,auto=False)
    coarse=snapshot(f,gas,z,T,case["mdot_kg_m2_s"])
    f.set_refine_criteria(ratio=2.5,slope=.05,curve=.1,prune=0.)
    f.solve(loglevel=0,auto=False)
    fine=snapshot(f,gas,z,T,case["mdot_kg_m2_s"])
    if f.transport_model!=model or bool(f.soret_enabled)!=soret:raise RuntimeError("Transport configuration mismatch")
    return coarse,fine

def at_points(solution,species,z):
    if species not in solution["species_names"]:raise ValueError("Species not in mechanism")
    z=np.asarray(z)
    if not np.isfinite(z).all() or np.any(z<solution["grid_m"][0]) or np.any(z>solution["grid_m"][-1]):raise ValueError("No spatial extrapolation")
    return np.interp(z,solution["grid_m"],solution["X"][solution["species_names"].index(species)])

def score_profile(z,measured,coarse,fine):
    z,m,c,f=map(lambda a:np.asarray(a,dtype=float),(z,measured,coarse,fine))
    if not len(z) or not all(a.shape==z.shape and np.isfinite(a).all() for a in (z,m,c,f)) or np.any(m<0):raise ValueError("Invalid matched profile")
    e=f-m;peak=float(m.max());numerical_scale=max(float(np.max(abs(f))),float(np.max(abs(c))),1e-8)
    grid_change=float(np.max(abs(c-f))/numerical_scale)
    return dict(n=len(z),rmse_X=float(np.sqrt(np.mean(e**2))),mae_X=float(np.mean(abs(e))),bias_X=float(np.mean(e)),peak_normalized_rmse=float(np.sqrt(np.mean(e**2))/peak) if peak>1e-12 else None,measured_peak_X=peak,predicted_peak_at_sampled_locations_X=float(f.max()),measured_peak_hab_mm=float(z[np.argmax(m)]*1000),predicted_peak_at_sampled_locations_hab_mm=float(z[np.argmax(f)]*1000),grid_relative_change=grid_change,grid_gate=bool(grid_change<=.03))
