"""Re-centre a stored response Jacobian on fresh tight native spectra and certify local convergence."""
import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os

import numpy as np
from scipy.optimize import minimize

from joint_profile import HERE,TIGHT,STEPS,BOUNDS,NAMES,BLOCKS,Native,JointData,params_dict

def main():
    pa=argparse.ArgumentParser(description=__doc__)
    pa.add_argument('source',type=Path)
    pa.add_argument('out',type=Path)
    pa.add_argument('--models',nargs='+',default=['reference','weak'])
    pa.add_argument('--iterations',type=int,default=6)
    for name,default in [('binary','boltzmann/class-ward'),('class-source','boltzmann/class_public-3.3.4'),
                         ('planck','likelihood/planck2018.npz'),('act','cache/response.npz'),('bao','bao/data'),('cache','joint-cache')]:
        pa.add_argument('--'+name,type=Path,default=HERE.parent/default)
    pa.add_argument('--transfer',type=Path,nargs=2)
    pa.add_argument('--transfer-primary',action='store_true')
    args=pa.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    data=JointData(args); solver=Native(args.binary,args.class_source,args.cache,precision=TIGHT,lmax=3100)
    def work(model):
        previous=json.loads((args.source/(model+'_result.json')).read_text())
        p=np.array([previous['parameters'][k] for k in NAMES])
        J=np.load(args.source/(model+'_projection.npz'))['jacobian']
        history=[]
        def predict(p):
            raw,rd=solver.run_native(p,model)
            return raw,rd,data.project(p,raw,rd)
        for j in range(args.iterations):
            raw,rd,v=predict(p)
            old=data.costs(v,p[-1],True).sum()
            def local(q):
                c=data.costs(v+J@q[:6],p[-1]+STEPS[-1]*q[-1],True).sum()
                return c if np.isfinite(c) else 1e10+float(q@q)
            bounds=list(zip(np.maximum((BOUNDS[:,0]-p)/STEPS,-1.5),np.minimum((BOUNDS[:,1]-p)/STEPS,1.5)))
            r=minimize(local,np.zeros(7),method='L-BFGS-B',bounds=bounds,options={'maxls':60,'ftol':1e-14,'gtol':3e-6,'eps':1e-5})
            step=r.x.copy()
            if old-local(step)<1e-5:
                break
            accepted=False
            for _ in range(5):
                p1=p+STEPS*step
                nraw,nrd,nv=predict(p1)
                new=data.costs(nv,p1[-1],True).sum()
                if new<=old-1e-5:
                    accepted=True
                    break
                step*=.5
            if not accepted:
                break
            history.append(dict(previous=float(old),new=float(new),max_scaled_step=float(np.max(abs(step)))))
            p,raw,rd,v=p1,nraw,nrd,nv
            print(model,j,new,flush=True)
            if old-new<3e-5:
                break
        raw,rd,v=predict(p); nc=data.costs(v,p[-1],False);smooth=data.costs(v,p[-1],True)
        res=dict(model=model,parameters=params_dict(p),rs_drag_Mpc=rd,block_names=BLOCKS,chi2_by_block=nc.tolist(),
             chi2=float(nc.sum()),chi2_interpolated_SimAll=float(smooth.sum()),cmb_primary=float(sum(nc[:4])),ACT=float(nc[-2]),
             DESI=float(nc[-1]),refinement=history)
        np.savetxt(args.out/(model+'_native.dat'),raw,fmt='%.11e',header='CLASS native dimensionless D_l, columns ell TT EE TE BB phiphi Tphi Ephi; see CLASS output convention')
        np.savez_compressed(args.out/(model+'_projection.npz'),compressed=v,jacobian=J)
        (args.out/(model+'_best.ini')).write_text(solver.ini(p,model+'_'))
        (args.out/(model+'_result.json')).write_text(json.dumps(res,indent=2)+'\n')
        print(model,'finished',float(nc.sum()),flush=True)
    with ThreadPoolExecutor(max_workers=len(args.models)) as pool:
        list(pool.map(work,args.models))
if __name__=='__main__':
    main()
