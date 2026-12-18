"""D8: separate, predeclared long-domain numerical recovery protocol."""
import numpy as np
from combustion_bench.burner_profiles import at_points,relative_profile_change,score_profile
from combustion_bench.burner_numerical_recovery import profile_changes
from combustion_bench.burner_multimechanism_continuation import TAIL_FACTORS,TAIL_OFFSETS,OUTLET_CASE,tail_ladders

CONFIGS=tuple((float(f),0.) for f in TAIL_FACTORS)+tuple((3.,float(t)) for t in TAIL_OFFSETS)
KEYS=tuple((f,t,g) for f,t in CONFIGS for g in (1,2,3))
LIMIT=.03
REPLAY_LIMIT=.001

def evaluate(z,measured,arrays,baseline,base_status):
    """Return independent replay and extended gates using only measured coordinates."""
    if set(arrays)!=set(KEYS) or set(baseline)!={1.,1.25,1.5}:raise ValueError("Incomplete grid/domain ladder")
    n=len(z)
    if not n or any(np.asarray(v).shape!=(n,) or not np.isfinite(v).all() or np.min(v)<-1e-10 for v in [*arrays.values(),*baseline.values()]):raise ValueError("Invalid predictions")
    changes=profile_changes([[arrays[f,0.,g] for g in (1,2,3)] for f in (1.,1.25,1.5)])
    old_pass=changes["grid_gate"] and changes["outlet_gate"]
    old_status="pass" if old_pass else "numerical_gate_failed"
    max_replay=max(relative_profile_change(arrays[f,0.,3],baseline[f]) for f in baseline)
    replay=old_status==base_status and max_replay<=REPLAY_LIMIT
    # Retain the D7 diagnostic's conservative all-configuration fine-grid maximum.
    max_grid=max(relative_profile_change(arrays[f,t,2],arrays[f,t,3]) for f,t in CONFIGS)
    ext=max(relative_profile_change(arrays[a,0.,3],arrays[b,0.,3]) for a,b in ((2.,2.5),(2.5,3.),(2.,3.)))
    thermal=max(relative_profile_change(arrays[3.,0.,3],arrays[3.,t,3]) for t in TAIL_OFFSETS)
    gate=bool(replay and max(max_grid,ext,thermal)<=LIMIT)
    err=score_profile(z,measured,arrays[3.,0.,2],arrays[3.,0.,3])
    old_err=score_profile(z,measured,baseline[1.],baseline[1.])
    return dict(status="extended_pass" if gate else "extended_gate_failed",
                original_status=base_status,recomputed_original_status=old_status,
                original_max_outlet=max(changes[k] for k in ("outlet_100_125","outlet_125_150","outlet_100_150")),
                original_replay_max=max_replay,replay_gate=bool(replay),max_fine_grid_all=max_grid,
                extended_2_to_3L_max=ext,terminal_temperature_max=thermal,
                original_to_3L=relative_profile_change(baseline[1.],arrays[3.,0.,3]),
                extended_grid_gate=bool(max_grid<=LIMIT),extended_outlet_gate=bool(ext<=LIMIT),
                terminal_gate=bool(thermal<=LIMIT),rmse_3L_X=err["rmse_X"],
                bias_3L_X=err["bias_X"],peak_normalized_rmse_3L=err["peak_normalized_rmse"],
                original_rmse_X=old_err["rmse_X"],original_bias_X=old_err["bias_X"],
                original_peak_normalized_rmse=old_err["peak_normalized_rmse"])

def raw_ladder(case,mechanism,states):
    """Full 24-snapshot source-cell record; no accuracy computed on synthetic tail."""
    if case["case_id"]!=OUTLET_CASE or set(states)!=set(CONFIGS):raise ValueError("Unregistered case or ladder")
    if any(len(v)!=3 for v in states.values()):raise ValueError("Incomplete grids")
    names=states[1.,0.][0]["species_names"]
    if any(s["species_names"]!=names for levels in states.values() for s in levels):raise ValueError("Mechanism roster changed")
    out=[]
    for row in case["observations"]:
        name=row["species"]
        for f,t,g in KEYS:
            y=float(at_points(states[f,t][g-1],name,[row["z_m"]])[0]) if name in names else None
            out.append(dict(mechanism=mechanism,case_id=case["case_id"],**row,
                            domain_factor=f,terminal_offset_K=t,grid_level=g,predicted_X=y))
    return out
