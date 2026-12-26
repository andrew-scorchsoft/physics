#!/usr/bin/env python3
"""Check sphericalisation against an explicit triaxial, positive-density deprojection of the measured projected dPIEs."""
import csv
from pathlib import Path
import numpy as np
from bullet_encounter import K,B,circular_dpie,orbit,offset,evidence


def gravity(core,sigma,ellipticity,angle,nodes=16):
    # The major/minor axes reproduce Eq. 3, with third (line-of-sight) axis 1
    # in the same units. The axis product is 1. This is a chosen deprojection.
    cos=np.cos(np.radians(angle));sin=np.sin(np.radians(angle))
    u,w=np.polynomial.legendre.leggauss(nodes);u=(1+u)/2;w=w/2
    x2=np.sqrt((1+ellipticity)/(1-ellipticity));y2=1/x2
    tx=1+(x2[...,None]-1)*u**2;ty=1+(y2[...,None]-1)*u**2
    coef=-(1.5*(sigma*K)**2*B/(B-core))[...,None]*2*w*u**2/np.sqrt(tx*ty)
    fx=coef/tx;fy=coef/ty;ux=u*u/tx;uy=u*u/ty;core2=core[...,None]**2
    def model(v):
        x=v[...,0]*cos+v[...,1]*sin;y=-v[...,0]*sin+v[...,1]*cos
        m2=x[...,None]**2*ux+y[...,None]**2*uy; density=1/(core2+m2)-1/(B*B+m2)
        gx=x*np.sum(fx*density,axis=-1);gy=y*np.sum(fy*density,axis=-1)
        return np.stack((gx*cos-gy*sin,gx*sin+gy*cos),axis=-1)
    return model


def main():
    out=Path(__file__).resolve().parent;d={k:v[:240] for k,v in dict(np.load(out/'merger_draws.npz')).items()}
    def hostcols(k):return np.stack([d[h+k] for h in ['H1','H2','H4']],axis=-1)
    rng=np.random.default_rng(731);v=rng.uniform(-2100,2100,(240,2));direct=circular_dpie(v,d['core'],d['sigma']); exact=gravity(d['core'],d['sigma'],d['H3e']*0,d['H3pa'],32)(v)
    err=np.max(np.linalg.norm(exact-direct,axis=1)/np.linalg.norm(direct,axis=1));
    if err>1e-4:raise ValueError(f'ellipsoid-to-sphere force discrepancy {err}')
    rows=[]
    for label,order in [('spherical',0),('triaxial',20),('triaxial',32)]:
        if order:
            d['ellipsoid_host']=gravity(hostcols('c'),hostcols('s'),hostcols('e'),hostcols('pa'),order)
            d['ellipsoid_sub']=gravity(d['core'],d['sigma'],d['H3e'],d['H3pa'],order)
        for name in ('1.2','1.8'):
            res=orbit(d,name,2600,0,1.,240);axis=res[1];perp=np.c_[-axis[:,1],axis[:,0]]
            for q in (0,.9):
                pred=offset(d,res,1.,q);par=np.sum(pred*axis,axis=1);side=np.sum(pred*perp,axis=1);e=evidence(d,pred,3)
                rows.append(dict(profile=label,order=order,history=name,q=q,n=len(par),median_parallel_kpc=np.median(par),median_perp_kpc=np.median(side),p16_parallel=np.quantile(par,.16),p84_parallel=np.quantile(par,.84),log_ratio_3kpc=e[0],ESS=e[1],sphere_32_check_max_relative=err))
                print(label,order,name,q,round(np.median(par),2),flush=True)
        with (out/'deprojection.csv').open('w') as f:
            wr=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n');wr.writeheader();wr.writerows(rows)


if __name__=='__main__':main()
