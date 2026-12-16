"""Python transcription of ThermoTwin-F formulas; not cross-executed against Fortran."""
import math
def _clamp(x,lo,hi):return min(max(x,lo),hi)
def flame_temperature_model(h2_vol_frac,T2_K,TIT_K,lam):
    return _clamp(2145.+125.*h2_vol_frac+.22*(T2_K-680.)+.18*(TIT_K-1400.)-35.*(lam-3.2),1750.,2450.)
def nox_ppm_model(h2_vol_frac,t_ad_K,load_frac=1.,o2_dry_pct=15.):
    thermal=math.exp(_clamp((t_ad_K-2100.)/115.,-3.,3.))
    load_gain=.65+.55*math.sqrt(_clamp(load_frac,.05,1.10))
    o2_gain=_clamp(1.+.15*(o2_dry_pct-15.)/5.,.75,1.25)
    return _clamp(23.*thermal*load_gain*o2_gain*(1.+1.20*h2_vol_frac),2.,220.)
def co_ppm_model(h2_vol_frac,t_ad_K,load_frac=1.):
    low_load=(1.-_clamp(load_frac,0.,1.))**2.2
    cold_gain=math.exp(_clamp((2050.-t_ad_K)/220.,-1.5,1.5))
    return _clamp((4.+42.*low_load)*cold_gain*(1.-.35*h2_vol_frac),1.,180.)
