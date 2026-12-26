"""Check the effect of the published SimAll floor at fixed cosmology near the joint optimum."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from joint_profile import HERE,BOUNDS
from cmb_likelihood import Planck


def check(v,cal,lp):
    lo,hi=BOUNDS[-1]
    turns=[]
    for ee in v[641:669]:
        base=ee/1.e-4
        ns=np.arange(max(1,np.ceil(base/hi**2)),np.floor(base/lo**2)+1)
        turns.extend(np.sqrt(base/ns))
    # Only SimAll is stepped. On this interval each remaining curve is smooth.
    def smooth(c):
        blocks=lp.costs(v,c)
        return sum(blocks[[0,1,3]])
    sol=minimize_scalar(smooth,bounds=(lo,hi),method='bounded',options={'xatol':1e-13})
    turning=np.array(turns)
    cands=np.unique(np.r_[lo,hi,cal,sol.x,turning-5e-12,turning+5e-12])
    cands=cands[(cands>=lo)&(cands<=hi)]
    scores=np.array([lp.costs(v,c).sum() for c in cands]);idc=scores.argmin()
    # Check that the smooth remainder decreases/increases on either side of its minimum.
    scan=np.sort(np.r_[np.linspace(lo,hi,201),sol.x])
    yy=np.array([smooth(c) for c in scan]);ii=yy.argmin()
    if np.max(np.diff(yy[:ii+1]),initial=0)>1e-7 or np.min(np.diff(yy[ii:]),initial=0)<-1e-7:
        raise ValueError('Smooth calibration remainder is not numerically unimodal')
    return dict(original_cal=float(cal),tested_cal=float(cands[idc]),delta_native_score=float(scores[idc]-lp.costs(v,cal).sum()),tested_candidates=len(scores))

if __name__=='__main__':
    pa=argparse.ArgumentParser(description=__doc__);pa.add_argument('folder',type=Path)
    pa.add_argument('--planck',type=Path,default=HERE.parent/'likelihood/planck2018.npz')
    args=pa.parse_args();lp=Planck(args.planck);result={}
    for file in args.folder.glob('*_result.json'):
        r=json.loads(file.read_text()); model=r['model'];v=np.load(args.folder/(model+'_projection.npz'))['compressed'][:669]
        result[model]=check(v,r['parameters']['A_planck'],lp)
    (args.folder/'calibration_check.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)
