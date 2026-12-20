"""One branch/case: exact pinned native grids and registered module continuation."""
import argparse,json,sys,time
from pathlib import Path
import numpy as np
import cantera as ct
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.reduced_reconstruction import *
from combustion_bench.burner_profiles import load_dataset,checked_snapshot
from combustion_bench.c2_pathway_ablation import fresh

def seed(raw,grid,species):
    names=raw["species"].tolist()
    fields={n:np.interp(grid,raw["z"],raw["Y"][names.index(n)]) if n in names else np.zeros(len(grid)) for n in species}
    return dict(grid=grid,fields=dict(velocity=np.interp(grid,raw["z"],raw["velocity"]),T=np.interp(grid,raw["z"],raw["T"]),**fields))

def checkpoint(raw):
    return dict(grid=raw["z"],fields=dict(velocity=raw["velocity"],T=raw["T"],**dict(zip(raw["species"].tolist(),raw["Y"],strict=True))))

def rate_state(rgas,s,pressure,vec):
    rgas.set_multiplier(1.)
    for i,factor in enumerate(vec):
        if factor!=1.:rgas.set_multiplier(float(factor),i)
    np.testing.assert_array_equal([rgas.multiplier(i) for i in range(rgas.n_reactions)],vec)
    f=np.empty((rgas.n_reactions,len(s["grid_m"])));r=np.empty_like(f);tot=np.empty((3,f.shape[1]));corr=0.
    k=rgas.species_index("CH3")
    for j,t in enumerate(s["T_K"]):
        raw=s["X"][:,j];norm=np.maximum(raw,0.);norm/=norm.sum()
        corr=max(corr,float(np.max(abs(norm-raw))))
        if corr>1e-6:raise ValueError("Rate state correction")
        rgas.TPX=float(t),float(pressure),norm
        f[:,j]=rgas.forward_rates_of_progress;r[:,j]=rgas.reverse_rates_of_progress
        tot[:,j]=[rgas.creation_rates[k],rgas.destruction_rates[k],rgas.net_production_rates[k]]
    rgas.set_multiplier(1.)
    return f,r,tot,corr

def run(a):
    t0=time.perf_counter();a.output.mkdir(parents=True,exist_ok=False)
    m=dict(protocol=PROTOCOL,branch=a.branch,case_id=a.case_id,status="started",registry_sha256=sha(a.registry),solver_sha256=sha(Path(__file__)))
    def save():(a.output/"manifest.json").write_text(json.dumps(m,indent=2)+"\n")
    def record(**r):
        r["elapsed_s"]=time.perf_counter()-t0
        with (a.output/"attempts.jsonl").open("a") as f:f.write(json.dumps(r)+"\n")
        print(json.dumps(r),flush=True)
    save()
    try:
        reg=json.loads(a.registry.read_text());registered(reg,ROOT/"data/mechanisms/gerasimov2023")
        pr=json.loads((a.preflight/"manifest.json").read_text())
        if pr["status"]!="preflight_passed" or pr["registry_sha256"]!=sha(a.registry) or pr["cantera"]!=ct.__version__:raise ValueError("Preflight identity")
        path=a.preflight/(a.branch+".yaml")
        if sha(path)!=pr["templates"][a.branch]["yaml_sha256"]:raise ValueError("Template hash")
        src,cases=load_dataset(a.dataset)
        if {k:src[k] for k in ("raw_sha256","normalized_sha256")}!=reg["source"]:raise ValueError("Source identity")
        case=next(c for c in cases if c["case_id"]==a.case_id)
        m.update(template_sha256=sha(path),preflight_sha256=sha(a.preflight/"manifest.json"),baseline_members={k:reg["baseline_members"][f"{k}__{a.case_id}"] for k in ("RMech1","RMech2")})
        coeff=pr["ch3_coefficients"];rgas=ct.Solution(str(path))
        if rgas.species_names!=reg["donor_species"] or rgas.n_reactions!=70:raise ValueError("Template topology")
        save()
        for level in LEVELS:
            reduced,rm=raw_anchor(a.reduced,reg,"RMech2",a.case_id,level);donor,dm=raw_anchor(a.donor,reg,"RMech1",a.case_id,level)
            for label,meta in (("RMech1",dm),("RMech2",rm)):
                if meta["identity"]["preflight"]["source_sha256"]!=pr["native"][label]["source_sha256"]:raise ValueError("Native source differs")
            grid=reduced["z"]
            raw0=reduced if a.branch=="reduced_common" else donor
            cp=seed(raw0,grid,rgas.species_names)
            prev=""
            for stage,v,start,end in plan(a.branch):
                gas,f=fresh(case,str(path),cp);vec=vector(reg["groups"],v)
                try:
                    for i,factor in enumerate(vec):
                        if factor!=1.:f.gas.set_multiplier(float(factor),i)
                    f.solve(loglevel=0,auto=False,refine_grid=False)
                    s=checked_snapshot(f,gas,case["z_m"],case["T_K"],case["mdot_kg_m2_s"])
                    actual=np.array([f.gas.multiplier(i) for i in range(gas.n_reactions)])
                    np.testing.assert_array_equal(actual,vec);np.testing.assert_array_equal(f.grid,grid)
                    if f.transport_model!="mixture-averaged" or f.soret_enabled or f.energy_enabled:raise ValueError("Model changed")
                    np.testing.assert_allclose([f.P,f.burner.mdot,f.burner.T],[case["pressure_Pa"],case["mdot_kg_m2_s"],case["burner_T_K"]],rtol=1e-12,atol=1e-12)
                    np.testing.assert_allclose(f.burner.X,[case["composition"].get(n,0.) for n in gas.species_names],rtol=1e-12,atol=1e-14)
                    qf,qr,tot,corr=rate_state(rgas,s,case["pressure_Pa"],vec)
                    raw=dict(z=s["grid_m"],T=s["T_K"],X=s["X"],Y=np.asarray(f.Y),velocity=np.asarray(f.velocity),density=np.asarray(f.density),species=np.array(gas.species_names),multipliers=actual,forward=qf,reverse=qr,species_rates=tot,normalization_correction=np.array(corr),factors=np.array(v),boundary=np.array([f.P,f.burner.mdot,f.burner.T]),inlet_X=np.asarray(f.burner.X),previous_stage=np.array(prev),endpoint=np.array(end))
                    if rateclosure(raw,coeff)>CLOSURE or not np.all(qf[vec==0]==0) or not np.all(qr[vec==0]==0):raise ValueError("Rate closure or disabled channel")
                    np.savez_compressed(a.output/f"{level}__{stage}.npz",**raw)
                    cp=checkpoint(raw);prev=stage;record(grid=level,stage=stage,factors=v,status="pass",grid_points=len(grid))
                finally:f.gas.set_multiplier(1.)
        m["status"]="solved"
    except Exception as e:
        m.update(status="failed",error=str(e),error_type=type(e).__name__)
        record(status="failed",error=str(e))
    m["wall_seconds"]=time.perf_counter()-t0;save()
    if m["status"]!="solved":raise RuntimeError("D20b solve slot incomplete")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--branch",choices=BRANCHES,required=True);p.add_argument("--case-id",required=True)
    for k in ("registry","dataset","preflight","reduced","donor","output"):p.add_argument("--"+k,type=Path,required=True)
    run(p.parse_args())
