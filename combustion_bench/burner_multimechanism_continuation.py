"""D7: generalize the verified D6 full-rate path without changing its gates."""
import numpy as np
from combustion_bench.burner_condition_continuation import (
    continue_target,checked,refine,seed_solver,TARGETS,ANCHOR,DOMAINS,extended_case,
)
from combustion_bench.burner_numerical_recovery import LABELS,profile_changes
from combustion_bench.burner_profiles import at_points,score_profile,accuracy_diagnostics

ALTERNATIVES=tuple(m for m in LABELS if m!="GRI30")
SLOTS=tuple((m,c) for m in ALTERNATIVES for c in TARGETS)
OUTLET_CASE="G2023_P1_H75_PHI12"
TAIL_FACTORS=(1.,1.25,1.5,2.,2.5,3.)
TAIL_OFFSETS=(-40.,40.)

def score_ladder(case,label,states):
    """Use the same D6 3x3 acceptance and original-domain extra-fine scores."""
    if len(states)!=3 or any(len(s)!=3 for s in states):raise ValueError("Require 3x3 numerical ladder")
    scores=[];points=[]
    for name in sorted({r["species"] for r in case["observations"]}):
        rows=sorted((r for r in case["observations"] if r["species"]==name),key=lambda r:r["z_m"])
        meta=dict(mechanism=label,case_id=case["case_id"],species=name,n=len(rows))
        if name not in states[0][-1]["species_names"]:
            scores.append(dict(**meta,status="unsupported_species"))
            points.extend(dict(mechanism=label,case_id=case["case_id"],**r,status="unsupported_species") for r in rows)
            continue
        z=[r["z_m"] for r in rows];m=[r["measured_X"] for r in rows]
        p=[[at_points(s,name,z) for s in levels] for levels in states]
        changes=profile_changes(p)
        err=score_profile(z,m,p[0][1],p[0][2]);err.pop("n");err.pop("grid_gate")
        state="pass" if changes["grid_gate"] and changes["outlet_gate"] else "numerical_gate_failed"
        scores.append(dict(**meta,status=state,**err,**changes,**accuracy_diagnostics(name,m,p[0][2])))
        points.extend(dict(mechanism=label,case_id=case["case_id"],**r,status=state,
                           predicted_X=float(a),extended_125_X=float(b),extended_150_X=float(c))
                      for r,a,b,c in zip(rows,p[0][2],p[1][2],p[2][2],strict=True))
    passed=all(r["status"] in ("pass","unsupported_species") for r in scores) and any(r["species"]=="CO" and r["status"]=="pass" for r in scores)
    return dict(mechanism=label,case_id=case["case_id"],status="pass" if passed else "numerical_gate_failed",
                domain_grid_points=[[s["grid_points"] for s in levels] for levels in states]),scores,points

def assess(anchor,case,label,mechanism,record):
    if (label,case["case_id"]) not in SLOTS:raise ValueError("Unregistered D7 slot")
    gas,f=continue_target(anchor,case,mechanism,record)
    states=[refine(gas,f,case,record,1.)]
    for factor in DOMAINS[1:]:
        ext=extended_case(case,factor)
        gas,f=seed_solver(ext,mechanism,states[-1][0],"physical")
        f.solve(loglevel=0,auto=False,refine_grid=False)
        checked(f,gas,ext)
        states.append(refine(gas,f,ext,record,factor))
    return score_ladder(case,label,states)

def tail_case(case,factor,offset=0.):
    """Preserve all measured knots; add artificial downstream tail only."""
    if factor not in TAIL_FACTORS or offset not in (0.,*TAIL_OFFSETS):raise ValueError("Unregistered tail")
    z=np.asarray(case["z_m"]);T=np.asarray(case["T_K"]);L=z[-1]
    if factor==1.:
        if offset:raise ValueError("Temperature perturbation requires tail")
        return dict(case,z_m=z.copy(),T_K=T.copy())
    if offset:
        if factor!=3.:raise ValueError("Offset tested only on the 3L domain")
        return dict(case,z_m=np.r_[z,1.25*L,factor*L],T_K=np.r_[T,T[-1]+offset,T[-1]+offset])
    return dict(case,z_m=np.r_[z,factor*L],T_K=np.r_[T,T[-1]])

def tail_ladders(anchor,case,mechanism,record):
    """Diagnostic only: do not change the D6 gate or select a new scoring domain."""
    if case["case_id"]!=OUTLET_CASE:raise ValueError("Unregistered outlet study")
    gas,f=continue_target(anchor,case,mechanism,record)
    states={(1.,0.):refine(gas,f,case,record,1.)}
    prev=states[(1.,0.)]
    for factor in TAIL_FACTORS[1:]:
        ext=tail_case(case,factor)
        gas,f=seed_solver(ext,mechanism,prev[0],"physical")
        f.solve(loglevel=0,auto=False,refine_grid=False);checked(f,gas,ext)
        def log(**r):record(terminal_offset_K=0.,**r)
        prev=refine(gas,f,ext,log,factor);states[(factor,0.)]=prev
    for offset in TAIL_OFFSETS:
        ext=tail_case(case,3.,offset)
        gas,f=seed_solver(ext,mechanism,states[(3.,0.)][0],"physical")
        f.solve(loglevel=0,auto=False,refine_grid=False);checked(f,gas,ext)
        def log(**r):record(terminal_offset_K=offset,**r)
        states[(3.,offset)]=refine(gas,f,ext,log,3.)
    return states

def tail_metrics(case,states):
    """Every comparison is on original measured coordinates, never on artificial tail."""
    from combustion_bench.burner_profiles import relative_profile_change,NUMERICAL_CHANGE_LIMIT
    expected={(f,0.) for f in TAIL_FACTORS}|{(3.,t) for t in TAIL_OFFSETS}
    if set(states)!=expected:raise ValueError("Incomplete tail ladder")
    metrics=[];points=[]
    for name in sorted({r["species"] for r in case["observations"]}):
        rows=sorted((r for r in case["observations"] if r["species"]==name),key=lambda r:r["z_m"])
        z=[r["z_m"] for r in rows];m=np.array([r["measured_X"] for r in rows])
        p={key:[at_points(s,name,z) for s in levels] for key,levels in states.items()}
        change=lambda a,b:relative_profile_change(p[a][-1],p[b][-1])
        grid={k:relative_profile_change(v[1],v[2]) for k,v in p.items()}
        original=profile_changes([p[(f,0.)] for f in (1.,1.25,1.5)])
        extended=max(change((a,0.),(b,0.)) for a,b in ((2.,2.5),(2.5,3.),(2.,3.)))
        thermal=max(change((3.,0.),(3.,t)) for t in TAIL_OFFSETS)
        maxgrid=max(grid.values())
        summary=dict(species=name,n=len(rows),original_gate=bool(original["grid_gate"] and original["outlet_gate"]),
                     original_max_outlet=max(original["outlet_100_125"],original["outlet_125_150"],original["outlet_100_150"]),
                     max_grid_all=maxgrid,extended_2_to_3L_max=extended,terminal_temperature_max=thermal,
                     original_to_3L=change((1.,0.),(3.,0.)),
                     extended_stability=bool(max(maxgrid,extended)<=NUMERICAL_CHANGE_LIMIT),
                     terminal_stability=bool(thermal<=NUMERICAL_CHANGE_LIMIT))
        metrics.append(summary)
        for (factor,offset),v in p.items():
            for r,y in zip(rows,v[-1],strict=True):
                points.append(dict(**r,domain_factor=factor,terminal_offset_K=offset,predicted_X=float(y)))
    return metrics,points
