import itertools,sys
from multiprocessing import Pool
from pathlib import Path
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.flame_speed import laminar_flame_speed
def job(args):
    h,p,b=args
    s=laminar_flame_speed(float(h),float(p),700.,float(b))
    return dict(h2_vol_pct=h,phi=p,T_K=700.,p_bar=b,s_L_m_s=s)
if __name__=="__main__":
    (ROOT/"results").mkdir(exist_ok=True)
    with Pool(2) as pool:
        rows=pool.map(job,list(itertools.product((0,10,20,30),(.45,.50,.55,.60),(1.,5.))),chunksize=1)
    pd.DataFrame(rows).to_csv(ROOT/"results/flame_speed.csv",index=False)
