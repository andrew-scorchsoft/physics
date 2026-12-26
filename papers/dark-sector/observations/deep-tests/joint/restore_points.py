#!/usr/bin/env python3
"""Rerun the exact recorded joint endpoints from their fitted parameters."""
import argparse
import json
from pathlib import Path
import numpy as np
from joint_profile import HERE,Native,JointData,TIGHT,NAMES

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('points',type=Path,help='released endpoint JSON array')
    for key,default in [('binary','boltzmann/class-ward'),('class-source','boltzmann/class_public-3.3.4'),
                         ('planck','likelihood/planck2018.npz'),('act','cache/response.npz'),('bao','bao/data'),('cache','joint-cache')]:
        parser.add_argument('--'+key,type=Path,default=HERE.parent/default)
    parser.add_argument('--halofit-pair',type=Path,nargs=2,metavar=('REF_LINEAR','REF_HALOFIT'))
    parser.add_argument('--out',type=Path,default=HERE/'restored')
    args=parser.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    s=Native(args.binary,args.class_source,args.cache,precision=TIGHT,lmax=3100)
    args.transfer=None;args.transfer_primary=False
    linear=JointData(args);nonlinear=None
    if args.halofit_pair:
        args.transfer=args.halofit_pair;args.transfer_primary=True
        nonlinear=JointData(args)
    report={}
    for r in json.loads(args.points.read_text()):
        label,model=r['case'],r['model']
        if label.startswith('halofit') and nonlinear is None:
            continue
        data=nonlinear if label.startswith('halofit') else linear
        p=np.array([r['parameters'][k] for k in NAMES])
        raw,rd=s.run_native(p,model);v=data.project(p,raw,rd)
        chi=data.costs(v,p[-1],False)
        err=float(max(abs(chi-r['chi2_by_block'])))
        if err>5e-4:
            raise ValueError(f'Failed {label}: {err}')
        report[label]=dict(total=float(sum(chi)),rs_drag_Mpc=rd,max_component_difference=err)
        np.savetxt(args.out/(label+'_native.dat'),raw,fmt='%.11e',header='CLASS native dimensionless D_l, columns ell TT EE TE BB phiphi Tphi Ephi; see CLASS output convention')
    (args.out/'check.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
