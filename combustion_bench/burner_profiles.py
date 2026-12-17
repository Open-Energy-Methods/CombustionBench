"""Prescribed-temperature burner-flame assessment, not temperature prediction."""
import csv,hashlib,json,math
from pathlib import Path
import numpy as np
import cantera as ct

DOI="10.3390/en16227489"
SPECIES=("CH4","H2","O2","AR")
EXPECTED={(p,h,phi) for p in (1.,3.,5.) for h in (25.,50.,75.) for phi in (.8,1.2)}
MODES={"mixture_averaged":("mixture-averaged",False),"multicomponent_soret":("multicomponent",True)}
# Gerasimov et al. (2023), Table 1: the six rows apply at 1, 3 and 5 atm.
# Keys are (nominal fuel H2 percent, nominal phi); values are mass flux in
# g/cm2/s followed by the four reported rounded mole fractions.
PUBLISHED_TABLE1={
    (25.,.8):(.04285,.062,.021,.168,.75),
    (25.,1.2):(.04098,.080,.027,.144,.75),
    (50.,.8):(.04513,.049,.049,.152,.75),
    (50.,1.2):(.04534,.061,.061,.128,.75),
    (75.,.8):(.04797,.030,.090,.131,.75),
    (75.,1.2):(.05226,.036,.108,.105,.75),
}
OUTLET_EXTENSION_FRACTION=.25
NUMERICAL_CHANGE_LIMIT=.03
# Table 2 accuracy estimates relative to the measured profile maximum;
# these are not standard deviations or independent confidence intervals.
REPORTED_ACCURACY={**dict.fromkeys(("H2","CH4","H2O","CO","O2","CO2"),.20),
                   **dict.fromkeys(("H","CH3","OH","C2H2","C2H4","CH2O","C2H6","HO2","H2O2"),.50),
                   "AR":.10}

def published_case_rows():
    for p,h,phi in sorted(EXPECTED):
        mdot,*x=PUBLISHED_TABLE1[h,phi]
        yield dict(zip(CASE_COLUMNS,(
            f"G2023_P{int(p)}_H{int(h)}_PHI{int(phi*10):02d}",p,h,phi,mdot,368.,*x,
            f"Table 1: H2={h:g}% phi={phi:g}; Section 2: p={p:g} atm and burner T=368 K"
        ),strict=True))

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
    raw=verified_file(root,manifest["raw_file"],manifest["raw_sha256"])
    if raw in {(root/name).resolve() for name in ("cases.csv","temperature.csv","species.csv","manifest.json")}:raise ValueError("Original supplement must be distinct from normalized files")
    inputs={k:verified_file(root,k,manifest["normalized_sha256"][k]) for k in ("cases.csv","temperature.csv","species.csv")}
    for name in ("source_exceptions.csv","coverage.csv"):
        if name in manifest["normalized_sha256"]:verified_file(root,name,manifest["normalized_sha256"][name])
    cases={};conditions=set()
    for r in read_csv(inputs["cases.csv"],CASE_COLUMNS):
        cid=r["case_id"];p,h,phi,mdot,T=(float(r[k]) for k in ("pressure_atm","nominal_h2_pct","nominal_phi","mass_flux_g_cm2_s","burner_T_K"))
        x={k:float(r["x_"+k]) for k in SPECIES}
        finite(p,h,phi,mdot,T,*x.values())
        if cid in cases or (p,h,phi) in conditions or (p,h,phi) not in EXPECTED or mdot<=0 or T!=368. or any(v<=0 for v in x.values()):raise ValueError("Invalid or duplicate operating condition")
        published=PUBLISHED_TABLE1[h,phi]
        if not np.allclose([mdot,*x.values()],published,rtol=0.,atol=1e-10):raise ValueError("Operating condition differs from published Table 1")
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
        if len({r["source_locator"] for r in o})!=len(o) or not any(r["species"]=="CO" for r in o):raise ValueError("Duplicate source cell or missing CO")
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

def checked_snapshot(flame,gas,z,T,mdot):
    # A converged Newton solve can still miss the independently checked raw-Y closure.
    # Retry only on that grid, with stricter solver tolerances; never renormalize outputs.
    try:
        return snapshot(flame,gas,z,T,mdot)
    except RuntimeError as err:
        if not str(err).startswith("Numerical gate failed:"):raise
        flame.flame.set_steady_tolerances(default=(1e-10,1e-15))
        flame.solve(loglevel=0,auto=False,refine_grid=False)
        return snapshot(flame,gas,z,T,mdot)

def solve(case,mode="mixture_averaged",offset=0.,mechanism="gri30.yaml"):
    if mode not in MODES:raise ValueError("Unknown transport mode")
    z=np.asarray(case["z_m"]);T=shifted_temperature(z,np.asarray(case["T_K"]),offset)
    validate_profile(z,T,case["burner_T_K"])
    gas=ct.Solution(mechanism);gas.TPX=case["burner_T_K"],case["pressure_Pa"],case["composition"]
    # Preserve the measured coordinate origin and every prescribed temperature knot.
    grid=np.unique(np.r_[np.linspace(0,z[-1],31),z])
    f=ct.BurnerFlame(gas,grid=grid);f.burner.mdot=case["mdot_kg_m2_s"]
    f.set_initial_guess()
    # Tighten nonlinear solution tolerances instead of relaxing the composition acceptance gate.
    f.flame.set_steady_tolerances(default=(1e-8,1e-13))
    f.flame.set_transient_tolerances(default=(1e-6,1e-12))
    f.flame.set_fixed_temp_profile(z/z[-1],T);f.energy_enabled=False
    f.transport_model="mixture-averaged"
    f.set_refine_criteria(ratio=3.,slope=.1,curve=.2,prune=0.)
    f.solve(loglevel=0,auto=False)
    model,soret=MODES[mode]
    if mode!="mixture_averaged":
        f.transport_model=model;f.soret_enabled=soret;f.solve(loglevel=0,auto=False)
    coarse=checked_snapshot(f,gas,z,T,case["mdot_kg_m2_s"])
    f.set_refine_criteria(ratio=2.5,slope=.05,curve=.1,prune=0.)
    f.solve(loglevel=0,auto=False)
    fine=checked_snapshot(f,gas,z,T,case["mdot_kg_m2_s"])
    if f.transport_model!=model or bool(f.soret_enabled)!=soret:raise RuntimeError("Transport configuration mismatch")
    return coarse,fine

def outlet_extension_case(case):
    """Numerical challenge only: append an isothermal tail; never a measured point."""
    z=np.asarray(case["z_m"],dtype=float);T=np.asarray(case["T_K"],dtype=float)
    validate_profile(z,T,case["burner_T_K"])
    return dict(case,z_m=np.r_[z,z[-1]*(1.+OUTLET_EXTENSION_FRACTION)],
                T_K=np.r_[T,T[-1]])

def relative_profile_change(a,b):
    a,b=map(lambda v:np.asarray(v,dtype=float),(a,b))
    if a.ndim!=1 or not len(a) or a.shape!=b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("Invalid matched numerical profiles")
    return float(np.max(abs(a-b))/max(float(np.max(abs(a))),float(np.max(abs(b))),1e-8))

def accuracy_diagnostics(species,measured,predicted):
    m,p=map(lambda v:np.asarray(v,dtype=float),(measured,predicted))
    relative=REPORTED_ACCURACY.get(species)
    if relative is None or m.max()<=1e-12:
        return dict(reported_accuracy_fraction_of_peak=relative,reported_accuracy_band_X=None,
                    fraction_within_reported_accuracy_band=None)
    band=float(relative*m.max())
    return dict(reported_accuracy_fraction_of_peak=relative,reported_accuracy_band_X=band,
                fraction_within_reported_accuracy_band=float(np.mean(abs(p-m)<=band)))

def at_points(solution,species,z):
    if species not in solution["species_names"]:raise ValueError("Species not in mechanism")
    z=np.asarray(z)
    if not np.isfinite(z).all() or np.any(z<solution["grid_m"][0]) or np.any(z>solution["grid_m"][-1]):raise ValueError("No spatial extrapolation")
    return np.interp(z,solution["grid_m"],solution["X"][solution["species_names"].index(species)])

def score_profile(z,measured,coarse,fine):
    z,m,c,f=map(lambda a:np.asarray(a,dtype=float),(z,measured,coarse,fine))
    if not len(z) or not all(a.shape==z.shape and np.isfinite(a).all() for a in (z,m,c,f)) or np.any(m<0):raise ValueError("Invalid matched profile")
    e=f-m;peak=float(m.max())
    grid_change=relative_profile_change(c,f)
    return dict(n=len(z),rmse_X=float(np.sqrt(np.mean(e**2))),mae_X=float(np.mean(abs(e))),bias_X=float(np.mean(e)),peak_normalized_rmse=float(np.sqrt(np.mean(e**2))/peak) if peak>1e-12 else None,measured_peak_X=peak,predicted_peak_at_sampled_locations_X=float(f.max()),measured_peak_hab_mm=float(z[np.argmax(m)]*1000),predicted_peak_at_sampled_locations_hab_mm=float(z[np.argmax(f)]*1000),grid_relative_change=grid_change,grid_gate=bool(grid_change<=NUMERICAL_CHANGE_LIMIT))
