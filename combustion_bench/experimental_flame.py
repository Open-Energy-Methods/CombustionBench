"""External methane-air flame-speed assessment against the NIST SHCDB.

The measurements are not used in fitting or in numerical solver tuning.
Source-reported uncertainty is retained but its statistical meaning is
not established here; no uncertainty-weighted score is calculated.
"""
import hashlib, math
from pathlib import Path
import numpy as np
import cantera as ct
from openpyxl import load_workbook
from .mixtures import make_unburnt

SOURCE_REVISION="b93ca7b0064fab0cba76557d197e591555563ff1"
SOURCE_BLOB="6669976bbfc87d7c7fd17b8a2fbb60350fedd6ac"
SOURCE_BYTES=24689
SOURCE_URL=f"https://raw.githubusercontent.com/davidasheen/shcdb/{SOURCE_REVISION}/methaneflame_py.xlsx"
SHEET="gu00"
REFERENCE_DOI="10.1016/S0010-2180(99)00142-X"
SOURCE_DOC="https://davidasheen.github.io/shcdb/methane_flame.html"
ATM_PA=101325.
EXPECTED_N=56

def verify_source(raw):
    blob=hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()
    if len(raw)!=SOURCE_BYTES or blob!=SOURCE_BLOB:raise ValueError("Pinned experimental workbook integrity mismatch")
    return hashlib.sha256(raw).hexdigest()

def read_gu_workbook(path,*,verify=True):
    path=Path(path)
    if verify:verify_source(path.read_bytes())
    wb=load_workbook(path,read_only=True,data_only=True)
    try:
        if SHEET not in wb.sheetnames:raise ValueError("Missing pinned source sheet")
        sheet=wb[SHEET]
        rows=iter(sheet.values);header=next(rows)
        expected=("Fuel2","X_fuel2","Fuel3","X_fuel3","Ox","Dil","Temp","Pres","Model","Exp_val","Exp_unc","Comment")
        if tuple(header[4:16])!=expected:raise ValueError(f"Unexpected source schema: {header}")
        out=[]
        for rownum,row in enumerate(rows,2):
            if all(x is None for x in row):continue
            if len(row)<16 or row[2]!="CH4" or row[4]!="N2" or row[6]!="N2" or float(row[5])!=0. or float(row[7])!=0. or float(row[8])!=2. or row[9]!="Air":
                raise ValueError(f"Unexpected fuel/oxidizer specification at row {rownum}")
            phi,T,p,s,u=(float(row[i]) for i in (3,10,11,13,14))
            if not all(math.isfinite(x) and x>0 for x in (phi,T,p,s,u)):raise ValueError(f"Invalid source numeric values row {rownum}")
            if not .5<=phi<=1.5 or not 250<=T<=450 or not .1<=p<=10.01 or not 1<=s<=200:raise ValueError(f"Unexpected experimental units/range row {rownum}")
            if "Gu" not in str(row[15]) or not str(row[1]).startswith("ghlw00_"):raise ValueError(f"Unexpected reference row {rownum}")
            out.append(dict(dataset="NIST_SHCDB_gu00",source_sheet=SHEET,source_row=rownum,experiment_id=str(row[1]),reference_doi=REFERENCE_DOI,phi=phi,T_unburned_K=T,pressure_atm=p,pressure_Pa=p*ATM_PA,h2_vol_pct=0.,measured_speed_cm_s=s,measured_speed_m_s=s/100.,source_exp_unc_raw=u))
        if verify and len(out)!=EXPECTED_N:raise ValueError(f"Expected {EXPECTED_N} data rows, found {len(out)}")
        if not out or len({x["experiment_id"] for x in out})!=len(out):raise ValueError("Empty or duplicate experiment identifiers")
        return out
    finally:wb.close()

def _quality(flame,gas):
    speed=float(flame.velocity[0]);mass=np.asarray(flame.density)*np.asarray(flame.velocity)
    flux_err=float(np.max(abs(mass-mass[0]))/max(abs(mass[0]),1e-30))
    if not math.isfinite(speed) or speed<=0 or not math.isfinite(flux_err) or flux_err>1e-4:
        raise RuntimeError("Invalid flame solution or mass-flux closure")
    return dict(speed_m_s=speed,grid_points=len(flame.grid),domain_width_m=float(flame.grid[-1]-flame.grid[0]),mass_flux_relative_residual=flux_err,temperature_exit_K=float(flame.T[-1]))

def solve_case(row,*,expanded=False):
    """Fixed coarse/fine numerical protocol, no measurement-based adjustment."""
    g=make_unburnt(0.,row["phi"],row["T_unburned_K"],row["pressure_Pa"])
    f=ct.FreeFlame(g,width=.04)
    f.transport_model="mixture-averaged"
    f.set_refine_criteria(ratio=3.,slope=.07,curve=.14)
    f.solve(loglevel=0,auto=True)
    coarse=_quality(f,g)
    f.set_refine_criteria(ratio=2.5,slope=.035,curve=.07)
    f.solve(loglevel=0,auto=False)
    fine=_quality(f,g)
    delta=abs(fine["speed_m_s"]-coarse["speed_m_s"])/fine["speed_m_s"]
    result={**{f"coarse_{k}":v for k,v in coarse.items()},**{f"fine_{k}":v for k,v in fine.items()}, "grid_refinement_relative_delta":delta,"grid_gate":bool(delta<=.03)}
    if expanded:
        g2=make_unburnt(0.,row["phi"],row["T_unburned_K"],row["pressure_Pa"])
        f2=ct.FreeFlame(g2,width=max(.08,2*fine["domain_width_m"]))
        f2.transport_model="mixture-averaged";f2.set_refine_criteria(ratio=2.5,slope=.035,curve=.07)
        f2.solve(loglevel=0,auto=True)
        wide=_quality(f2,g2);diff=abs(wide["speed_m_s"]-fine["speed_m_s"])/fine["speed_m_s"]
        result.update({**{f"wide_{k}":v for k,v in wide.items()},"domain_relative_delta":diff,"domain_gate":bool(diff<=.02)})
    return result

def errors(measured,predicted):
    a=np.asarray(measured,dtype=float);b=np.asarray(predicted,dtype=float)
    if a.shape!=b.shape or a.ndim!=1 or not len(a) or not np.isfinite(a).all() or not np.isfinite(b).all() or np.any(a<=0) or np.any(b<=0):raise ValueError("Invalid matched flame-speed observations")
    e=b-a
    return dict(n=len(a),rmse_m_s=float(np.sqrt(np.mean(e**2))),mae_m_s=float(np.mean(abs(e))),bias_m_s=float(np.mean(e)),mape_pct=float(np.mean(abs(e/a))*100),median_abs_pct=float(np.median(abs(e/a))*100),max_abs_pct=float(np.max(abs(e/a))*100))
