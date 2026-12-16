"""Run separate residence audit; do not overwrite baseline results."""
import sys
from pathlib import Path
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.residence_audit import audit_network_point,extinction_bracket
def main():
    out=ROOT/"results"/"residence_audit";out.mkdir(parents=True,exist_ok=True)
    cases=[audit_network_point(h,p,t,b,pressure) for pressure in (5.,20.) for t in (1.,2.,5.) for h in (0.,10.,20.,30.) for p in (.45,.50,.60) for b in ("nominal_inlet","actual_inventory")]
    d=pd.DataFrame(cases);d.to_csv(out/"network.csv",index=False)
    e=pd.DataFrame([extinction_bracket(h,t,b,pressure) for pressure in (5.,20.) for t in (1.,2.,5.) for h in (0.,30.) for b in ("nominal_inlet","actual_inventory")])
    e.to_csv(out/"extinction.csv",index=False)
    print("Network cases",len(d),"Extinction brackets",len(e))
    print(d[(d.p_bar==20)&(d.requested_ms==2)&(~d.extinguished)].groupby("basis").actual_inventory_ms.agg(["min","max"]).to_string())
    print(e[(e.p_bar==20)&(e.requested_ms==2)][["h2_vol_pct","basis","phi_mid","actual_ms_hot"]].to_string(index=False))
if __name__=="__main__":main()
