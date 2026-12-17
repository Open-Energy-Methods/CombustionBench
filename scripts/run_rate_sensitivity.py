"""v0.3-D matched in-memory reaction-rate perturbation campaign."""
import sys,json,hashlib,platform,itertools
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import cantera as ct
import numpy as np
import pandas as pd
from combustion_bench.mechanism_compare import primary_for
from combustion_bench.quench import study_case
from combustion_bench.rate_sensitivity import GROUPS,FIELDS,groups,simulate,sensitivity
CASES=(("representative_CH4",20.,0.,.55,.25),("representative_H2",20.,30.,.55,.25),("lean_CH4",5.,0.,.45,.5),("lean_H2",5.,30.,.45,.5))
def main():
    out=ROOT/"results/rate_sensitivity";out.mkdir(parents=True,exist_ok=True)
    alt=ROOT/"data/mechanisms/CRECK159.yaml";src=json.loads((alt.parent/"source.json").read_text())
    if src.get("status")!="preflight_passed" or src.get("label")!="CRECK159" or hashlib.sha256(alt.read_bytes()).hexdigest()!=src["sha256"]:raise RuntimeError("Alternative mechanism integrity failed")
    rows=[];checks=[];mapping=[];sens=[]
    for label,mech in (("GRI30","gri30.yaml"),("CRECK159",str(alt.resolve()))):
        gas=ct.Solution(mech)
        for group,indices in groups(gas).items():
            mapping.extend(dict(mechanism=label,group=group,reaction_index=j,equation=gas.reaction_equation(j) if hasattr(gas,"reaction_equation") else gas.reaction_equations()[j]) for j in indices)
        for case,p,h,phi,air in CASES:
            primary,_=primary_for(mech,h,phi,p)
            for u in (0.,1e5,5e5):
                meta=dict(mechanism=label,case=case,p_bar=p,h2_vol_pct=h,phi_primary=phi,air_mass_per_primary=air,specific_UA_W_per_kg_K=u)
                base=simulate(primary,air,u);rows.extend(dict(**meta,**r) for r in base)
                previous=study_case(primary,air,u,n_per_interval=320)
                for a,b in zip(base,previous,strict=True):
                    for k in FIELDS[:5]:
                        expected=b["exit_"+k];diff=abs(a[k]-expected);tol=.001 if k=="T_K" else 1e-9+.001*abs(expected)
                        if diff>tol:raise RuntimeError("Unperturbed baseline mismatch")
                        checks.append(dict(**meta,time_ms=a["time_ms"],field=k,reference=expected,audit=a[k],abs_delta=diff,tolerance=tol))
                # Wider perturbations only at strong cooling: assess finite-step nonlinearity.
                for group in GROUPS:
                    for lo,hi in ((.8,1.25),(.5,2.)) if u==5e5 else ((.8,1.25),):
                        low=simulate(primary,air,u,group,lo);high=simulate(primary,air,u,group,hi)
                        rows.extend(dict(**meta,**r) for r in low+high)
                        for a,b,c in zip(low,base,high,strict=True):
                            assert a["time_ms"]==b["time_ms"]==c["time_ms"]
                            assert abs(a["initial_NOx"]-b["initial_NOx"])<1e-12 and abs(c["initial_NOx"]-b["initial_NOx"])<1e-12
                            for field in (*FIELDS,"net_NOx_change"):
                                s=sensitivity(a[field],b[field],c[field],lo,hi)
                                sens.append(dict(**meta,group=group,time_ms=b["time_ms"],field=field,low_factor=lo,high_factor=hi,low=a[field],baseline=b[field],high=c[field],**s))
    d=pd.DataFrame(rows);s=pd.DataFrame(sens);ck=pd.DataFrame(checks)
    keys=["mechanism","case","specific_UA_W_per_kg_K","group","time_ms"]
    assert len(d)==1032 and len(ck)==360 and len(s)==4800 and not d.duplicated(keys+["factor"]).any()
    assert np.isfinite(s.absolute_log_rate_secant).all()
    narrow=s[s.low_factor==.8];wide=s[s.low_factor==.5]
    pairs=narrow.merge(wide,on=keys+["field"],validate="one_to_one",suffixes=("_narrow","_wide"))
    pairs["absolute_secant_difference"]=pairs.absolute_log_rate_secant_wide-pairs.absolute_log_rate_secant_narrow
    pairs["sign_agreement"]=np.sign(pairs.absolute_log_rate_secant_wide)==np.sign(pairs.absolute_log_rate_secant_narrow)
    for name,frame in (("sweep",d),("sensitivities",s),("step_comparison",pairs),("baseline_checks",ck),("reaction_groups",pd.DataFrame(mapping))):frame.to_csv(out/(name+".csv"),index=False)
    m=dict(python=platform.python_version(),cantera=ct.__version__,numpy=np.__version__,pandas=pd.__version__,alternative_source=src,source_sha256=hashlib.sha256((ROOT/"combustion_bench/rate_sensitivity.py").read_bytes()).hexdigest(),trajectories=len(d)//3,sweep_rows=len(d),baseline_checks=len(ck),sensitivity_rows=len(s),step_comparisons=len(pairs),checks={k:float(d[k].abs().max()) for k in ("mass_residual","element_residual","pressure_residual","energy_residual_scaled","N_atom_residual")})
    (out/"manifest.json").write_text(json.dumps(m,indent=2)+"\n")
    print(json.dumps(m,indent=2))
    print("Selected lean hydrogen, strong cooling, 20 ms, narrow secants")
    print(narrow[(narrow.case=="lean_H2")&(narrow.specific_UA_W_per_kg_K==5e5)&(narrow.time_ms==20)&narrow.field.isin(["NO2_mol_per_kg_primary","net_NOx_change","CO_mol_per_kg_primary"])][["mechanism","group","field","absolute_log_rate_secant","baseline_normalized_secant"]].to_string(index=False))
if __name__=="__main__":main()
