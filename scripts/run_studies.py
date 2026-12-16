import sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import pandas as pd
from combustion_bench.compare import species_ratio_vs_h2,reference_point_check,tad_shift_vs_h2
from combustion_bench.equilibrium import equilibrium_sweep
from combustion_bench.reactor_network import blowout_sweep,network_sweep
R=ROOT/"results";R.mkdir(exist_ok=True)
equilibrium_sweep().to_csv(R/"equilibrium.csv",index=False)
net=network_sweep();net.to_csv(R/"reactor_network.csv",index=False)
tad_shift_vs_h2().to_csv(R/"compare_tad_shift.csv",index=False)
pd.Series(reference_point_check()).to_csv(R/"compare_reference_point.csv",header=False)
species_ratio_vs_h2(net,"no").to_csv(R/"compare_nox_ratio.csv",index=False)
species_ratio_vs_h2(net,"co").to_csv(R/"compare_co_ratio.csv",index=False)
blowout_sweep().to_csv(R/"lean_blowout.csv",index=False)
