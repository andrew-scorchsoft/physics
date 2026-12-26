#!/usr/bin/env python3
"""Response to varying the matching epoch within a nested family of C² potentials."""
import csv
import json
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq
from early_extension import Branches,YC,model,h_visibility,horizon_bound

HERE=Path(__file__).resolve().parent
OBSERVED=.0104109

@lru_cache(maxsize=256)
def calc(zj,step=.1):
    b=Branches(zj,step,check_physical=False)
    eg=b.E(np.log1p(1089))/model.totals(-np.log1p(1089))[0]
    nominal,_=horizon_bound(b,500)
    relaxed,_=horizon_bound(b,500,.5)
    if b.sol is None:
        xmin=b.xj
    else:
        nn=np.linspace(b.yjoin,YC,1501)
        x,p=b.sol(nn)
        if np.min(np.diff(x)) < -1e-9:
            raise ValueError("Backward history leaves polynomial domain")
        xmin=float(x.min())
    return float(eg),float(nominal),float(relaxed),xmin,float(b.umin)

def main():
    joins=[3.,4.,5.,7.,10.,15.,20.,30.,50.,75.,100.,150.,200.,300.,500.,750.,1089.,2000.,5000.,10000.]
    rows=[]
    for z in joins:
        a=calc(z)
        rows.append([z,a[0],100*a[1],100*a[2],a[3],a[4]])
    with (HERE/'onset-sweep.csv').open('w') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['zj','H1089_over_Href','100theta_causal_upper_z500','100theta_causal_upper_z500_half_radiation_Hfloor',
                      'minimum_sampled_chi_outside_join_M','global_quadratic_min_U_over_M2H02'])
        out.writerows(rows)
    def cross(index,target):
        bracket=[(lo,hi) for lo,hi in zip(joins,joins[1:]) if (calc(lo)[index]-target)*(calc(hi)[index]-target)<0]
        found=[]
        for lo,hi in bracket:
            roots=[]
            for step in [.10,.035]:
                root=brentq(lambda z:calc(z,step)[index]-target,lo,hi,xtol=1e-7)
                roots.append(root)
            if abs(roots[1]-roots[0])>1e-4:raise ArithmeticError("Root convergence failed")
            b=Branches(roots[-1],.035,check_physical=False)
            control=h_visibility(b.E)
            found.append(dict(bracket=[lo,hi],root=roots[-1],root_change_on_smaller_steps=abs(roots[1]-roots[0]),
                              hydrogen_transmission_z500_to20=control['transmission_from_z500_to20']))
        return found
    cs={"nominal_causal_upper_eq_obs":cross(1,OBSERVED),"half_radiation_floor_upper_eq_obs":cross(2,OBSERVED),
        "H1089_1pct_excess":cross(0,1.01),"H1089_10pct_excess":cross(0,1.10),"H1089_100pct_excess":cross(0,2.)}
    (HERE/'onset-thresholds.json').write_text(json.dumps(cs,indent=2)+'\n')
    print(json.dumps(cs,indent=2))
if __name__=='__main__':main()
