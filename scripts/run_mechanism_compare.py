"""v0.3-B matched GRI-Mech 3.0 vs CRECK159, fail closed."""
import sys,itertools,json,platform,hashlib,warnings
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import cantera as ct
import numpy as np
import pandas as pd
from combustion_bench.mechanism_compare import preflight,primary_for,run_matched,safe_ratio,MEASURES
from combustion_bench.quench import primary_state,study_case

def main():
    out=ROOT/"results"/"mechanism_compare";out.mkdir(parents=True,exist_ok=True)
    alt=ROOT/"data/mechanisms/CRECK159.yaml";src=json.loads((alt.parent/"source.json").read_text())
    if src.get("status")!="preflight_passed" or src.get("label")!="CRECK159":raise RuntimeError("CRECK source preflight not accepted")
    if hashlib.sha256(alt.read_bytes()).hexdigest()!=src["sha256"]:raise RuntimeError("Alternate mechanism integrity failure")
    gri=next((Path(d)/"gri30.yaml" for d in ct.get_data_directories() if (Path(d)/"gri30.yaml").is_file()),None)
    if gri is None:raise RuntimeError("Missing GRI mechanism source file")
    mechanisms={"GRI30":str(gri.resolve()),"CRECK159":str(alt.resolve())}
    rows=[];primary_rows=[];baseline=[];metadata={}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("once")
        for label,mech in mechanisms.items():
            metadata[label]=dict(**preflight(mech),sha256=hashlib.sha256(Path(mech).read_bytes()).hexdigest())
            for p,h,phi in itertools.product((5.,20.),(0.,30.),(.45,.55)):
                primary,info=primary_for(mech,h,phi,p)
                meta=dict(mechanism=label,p_bar=p,h2_vol_pct=h,phi_primary=phi)
                primary_rows.append(dict(**meta,**info))
                old=primary_state(h,phi,p) if label=="GRI30" else None
                for air,u in itertools.product((.25,.5),(0.,1e5,5e5)):
                    outputs=run_matched(primary,air,u)
                    rows.extend(dict(**meta,**r) for r in outputs)
                    if old is not None:
                        reference=study_case(old,air,u,n_per_interval=320)
                        for a,b in zip(reference,outputs):
                            for k in MEASURES:
                                diff=abs(a[k]-b[k]);tol=.001 if k=="exit_T_K" else 1e-9+1e-3*abs(a[k])
                                if diff>tol:raise RuntimeError("GRI baseline endpoint mismatch")
                                baseline.append(dict(**meta,air_mass_per_primary=air,specific_UA_W_per_kg_K=u,quench_ms=a["quench_ms"],field=k,baseline=a[k],comparison=b[k],abs_delta=diff,tolerance=tol))
        warning_rows=sorted(set(str(w.message) for w in caught))
    d=pd.DataFrame(rows);pr=pd.DataFrame(primary_rows)
    keys=["p_bar","h2_vol_pct","phi_primary","air_mass_per_primary","specific_UA_W_per_kg_K","quench_ms"]
    assert len(d)==288 and len(pr)==16 and len(baseline)==720 and not d.duplicated(["mechanism",*keys]).any()
    assert np.isfinite(d[list(MEASURES)].to_numpy()).all()
    assert np.isfinite(pr[["T_equilibrium_K","T_psr_K","T_primary_K"]].to_numpy()).all()
    m=d[d.mechanism=="GRI30"][keys+list(MEASURES)].merge(d[d.mechanism!="GRI30"][keys+list(MEASURES)],on=keys,validate="one_to_one",suffixes=("_GRI30","_CRECK159"))
    assert len(m)==144
    for k in MEASURES:
        m[k+"_delta"]=m[k+"_CRECK159"]-m[k+"_GRI30"]
        if k!="exit_T_K":
            m[k+"_ratio"]=[safe_ratio(n,b) for n,b in zip(m[k+"_CRECK159"],m[k+"_GRI30"])]
    # Matched hydrogen response and cooling response: compare within mechanism first.
    hb=[k for k in keys if k!="h2_vol_pct"]
    hyd=d[d.h2_vol_pct==0][["mechanism",*hb,*MEASURES]].merge(d[d.h2_vol_pct==30][["mechanism",*hb,*MEASURES]],on=["mechanism",*hb],validate="one_to_one",suffixes=("_CH4","_H2"))
    cb=[k for k in keys if k!="specific_UA_W_per_kg_K"]
    cool=d[d.specific_UA_W_per_kg_K>0][["mechanism",*keys,*MEASURES]].merge(d[d.specific_UA_W_per_kg_K==0][["mechanism",*cb,*MEASURES]],on=["mechanism",*cb],validate="many_to_one",suffixes=("","_adiabatic"))
    for k in MEASURES:
        hyd[k+"_delta"]=hyd[k+"_H2"]-hyd[k+"_CH4"]
        cool[k+"_delta"]=cool[k]-cool[k+"_adiabatic"]
        if k!="exit_T_K":
            hyd[k+"_ratio"]=[safe_ratio(n,b) for n,b in zip(hyd[k+"_H2"],hyd[k+"_CH4"])]
            cool[k+"_ratio"]=[safe_ratio(n,b) for n,b in zip(cool[k],cool[k+"_adiabatic"])]
    for name,frame in [("primary_states",pr),("sweep",d),("mechanism_pairs",m),("hydrogen_pairs",hyd),("cooling_pairs",cool),("baseline_endpoint_check",pd.DataFrame(baseline))]:frame.to_csv(out/(name+".csv"),index=False)
    # Agreement of response signs; ties use a declared numerical deadband.
    signs=[]
    for name,frame,ks in [("hydrogen",hyd,hb),("cooling",cool,keys)]:
        for k in MEASURES:
            x=frame.pivot(index=ks,columns="mechanism",values=k+"_delta").reset_index()
            tol=1e-4 if k=="exit_T_K" else 1e-10
            a=np.where(abs(x.GRI30)<=tol,0,np.sign(x.GRI30));b=np.where(abs(x.CRECK159)<=tol,0,np.sign(x.CRECK159))
            x["agree"]=a==b
            for pressure,g in x.groupby("p_bar"):signs.append(dict(response=name,field=k,p_bar=pressure,n=len(g),sign_agreement=int(g.agree.sum()),deadband=tol))
    pd.DataFrame(signs).to_csv(out/"sign_agreement.csv",index=False)
    checks={k:float(d[k].abs().max()) for k in ("mass_residual","element_residual","pressure_residual","energy_residual_scaled","mix_element_residual","mix_enthalpy_residual_scaled","mix_species_residual")}
    manifest=dict(python=platform.python_version(),cantera=ct.__version__,numpy=np.__version__,pandas=pd.__version__,mechanisms=metadata,alternative_source=src,primary_states=len(pr),parcel_integrations=96,sweep_rows=len(d),mechanism_pairs=len(m),hydrogen_pairs=len(hyd),cooling_pairs=len(cool),baseline_checks=len(baseline),checks=checks,warnings=warning_rows,ratio_denominator_floor=1e-12)
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    print(json.dumps(manifest,indent=2))
    print("Mechanism differences by pressure")
    for p,g in m.groupby("p_bar"):
        print(p,g[[k+"_delta" for k in MEASURES]].agg(["min","median","max"]).to_string())
    print("Matched response sign agreement")
    print(pd.DataFrame(signs).to_string(index=False))
if __name__=="__main__":main()
