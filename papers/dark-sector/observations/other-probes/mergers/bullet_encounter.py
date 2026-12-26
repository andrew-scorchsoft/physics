#!/usr/bin/env python3
"""Finite-time Bullet Cluster pilot, marginalising over 1,200 matched CANUCS lens-model draws."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import log_ndtr, logsumexp


K=1.022712165045695 # km/s -> kpc/Gyr
H0=.07*K; OM=.3; OL=.7; OBS_A=1/1.296; B=2000.


def epoch(name,t):
    if name=='Newton': return np.zeros_like(t),np.zeros_like(t)
    arg=np.arcsinh(np.sqrt(OL/OM)*OBS_A**1.5)+1.5*np.sqrt(OL)*H0*t
    a=(np.sinh(arg)*np.sqrt(OM/OL))**(2/3); n=np.log(a)
    def dx(n,x):return np.sqrt(.75*(1-1/x)/(OM+OL*np.exp(3*n)))
    s=solve_ivp(dx,(-np.log(4),0),[float(name)],rtol=1e-12,atol=1e-14,dense_output=True,method='DOP853')
    x=s.sol(n)[0]; kappa=H0*np.sqrt(OM/a**3+OL)*dx(n,x)/x
    return 2/x**2,kappa


def circular_dpie(vec,core,sigma):
    """Spherical density profile from Eq. (1); sigma is Lenstool's sigma_lt, in km/s."""
    r=np.sqrt(np.sum(vec*vec,axis=-1)); small=r<.001*core;safe=np.maximum(r,1e-25)
    h=(B*np.arctan(r/B)-core*np.arctan(r/core))/safe**3
    h=np.where(small,(1/core**2-1/B**2)/3-r**2*(1/core**4-1/B**4)/5,h)
    return (-3*(sigma*K)**2*B/(B-core)*h)[...,None]*vec


def geometry(d):
    centres=np.stack([np.c_[d[h+'x'],d[h+'y']] for h in ['H1','H2','H4']],axis=1)
    cs=np.stack([d[h+'c'] for h in ['H1','H2','H4']],axis=1);ss=np.stack([d[h+'s'] for h in ['H1','H2','H4']],axis=1)
    # Total spherical dPIE mass scales as sigma_lt^2 * fixed cut radius.
    centre=np.sum(centres*ss[:,:,None]**2,axis=1)/np.sum(ss**2,axis=1)[:,None]; axis=-centre/np.linalg.norm(centre,axis=1)[:,None]
    if 'ellipsoid_host' in d:
        def host(pos): return np.sum(d['ellipsoid_host'](pos[:,None,:]-centres),axis=1)
    else:
        def host(pos): return np.sum(circular_dpie(pos[:,None,:]-centres,cs,ss),axis=1)
    return host,centre,axis


def orbit(d,name,velocity,angle,duration,steps):
    # The observed luminous centre anchors the reference orbit, independently of the measured halo offset.
    host,centre,axis=geometry(d); n=len(axis); perp=np.c_[-axis[:,1],axis[:,0]]; th=np.radians(angle)
    V0=velocity*K*(axis*np.cos(th)+perp*np.sin(th));state=np.c_[np.zeros_like(V0),V0];dt=duration/(2*steps)
    times=np.linspace(-duration,0,4*steps+1); alpha,kap=epoch(name,times)
    path=np.empty((2*steps+1,n,4));path[-1]=state
    for i in range(2*steps,0,-1):
        def rhs(j,y):return np.c_[y[:,2:],(1+alpha[j])*host(y[:,:2])+kap[j]*y[:,2:]]
        j=2*i;k1=rhs(j,state);k2=rhs(j-1,state-.5*dt*k1);k3=rhs(j-1,state-.5*dt*k2);k4=rhs(j-2,state-dt*k3)
        state=state-dt*(k1+2*k2+2*k3+k4)/6;path[i-1]=state
    close=np.argmin(np.linalg.norm(path[:,:,:2]-centre[None,:,:],axis=-1),axis=0); tperi=-duration+close*dt
    return host,axis,path,alpha[::2],kap[::2],-tperi


def offset(d,prepared,duration,response,adiabatic=True):
    host,axis,path,alpha,kap,tperi=prepared; steps=(len(path)-1)//2;dt=duration/steps
    ext=np.stack([host(row[:,:2]) for row in path]); q=response
    state=np.zeros((len(axis),4)); nu2=(K*d['sigma'])**2*(1+d['core']/B)/d['core']**2
    if adiabatic:
        state[:,:2]=(q-1)*(alpha[0]*ext[0]+kap[0]*path[0,:,2:])/(nu2*(1+q*alpha[0]))[:,None]
    def rhs(j,y):
        pos=y[:,:2];vel=y[:,2:];ref=path[j]
        tide=host(ref[:,:2]+pos)-ext[j]; bulk=(q-1)*(alpha[j]*ext[j]+kap[j]*ref[:,2:]);
        restore=d['ellipsoid_sub'](pos) if 'ellipsoid_sub' in d else circular_dpie(pos,d['core'],d['sigma']);acc=(1+q*alpha[j])*(tide+restore)+bulk+q*kap[j]*vel
        return np.c_[vel,acc]
    for i in range(steps):
        j=2*i;k1=rhs(j,state);k2=rhs(j+1,state+.5*dt*k1);k3=rhs(j+1,state+.5*dt*k2);k4=rhs(j+2,state+dt*k3)
        state=state+dt*(k1+2*k2+2*k3+k4)/6
    return state[:,:2]


def evidence(d,model,width):
    obs=np.c_[d['dx'],d['dy']]; num=-np.sum((obs-model)**2,axis=1)/(2*width**2);den=-np.sum(obs**2,axis=1)/(2*width**2)
    # Replacing the source's uniform centre prior by a normal on the same box
    # needs the normalisation for each (model-dependent) centre. Reflect positive
    # limits to the lower tail to retain precision far from the reference box.
    bounds=(np.array([[186.076-195,49.620-60],[186.076-175,49.620-40]])*4.413024056398094)
    def log_norm(mean):
        a=(bounds[0]-mean)/width;b=(bounds[1]-mean)/width
        left=np.where(a>0,-b,a);right=np.where(a>0,-a,b);lr=log_ndtr(right);ll=log_ndtr(left)
        return np.sum(lr+np.log(-np.expm1(ll-lr)),axis=-1)
    overlap=logsumexp(num)-logsumexp(den)
    num-=log_norm(model);den-=log_norm(np.zeros_like(model))
    def lr(sel):return logsumexp(num[sel])-logsumexp(den[sel])
    return float(lr(slice(None))),float(np.exp(2*logsumexp(num)-logsumexp(2*num))),float(abs(lr(slice(None,None,2))-lr(slice(1,None,2)))),float(overlap)



def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--steps',type=int,default=260);p.add_argument('--draws',type=int,default=1200);p.add_argument('--central',action='store_true');args=p.parse_args();out=Path(__file__).resolve().parent
    d={k:v[:args.draws] for k,v in dict(np.load(out/'merger_draws.npz')).items()};rows=[]
    cases=[('central',2600,0,1.,True),('slower',2000,0,1.,True),('faster',3500,0,1.,True),('angle_minus',2600,-12,1.,True),('angle_plus',2600,12,1.,True),('early_release',2600,0,1.3,True),('coincident_release',2600,0,1.,False)]
    for name in ('Newton','1.2','1.8'):
        for case,v,angle,duration,adiabatic in (cases[:1] if name=='Newton' or args.central else cases):
            prep=orbit(d,name,v,angle,duration,args.steps);axis=prep[1];perp=np.c_[-axis[:,1],axis[:,0]]
            for q in ((0,.5,.9,1.) if case=='central' and name!='Newton' else (0.,)):
                mod=offset(d,prep,duration,q,adiabatic);phi=prep[-1]; par=np.sum(mod*axis,axis=1); side=np.sum(mod*perp,axis=1)
                info=dict(history=name,case=case,charge_fraction=q,speed_kms=v,angle_deg=angle,lookback_Gyr=duration,n=len(mod),alpha_obs=prep[3][-1],kappa_obs_per_Gyr=prep[4][-1],t_pericentre_median_Gyr=np.median(phi),parallel_p16=np.quantile(par,.16),parallel_median=np.median(par),parallel_p84=np.quantile(par,.84),perpendicular_median=np.median(side),radius_median=np.median(np.linalg.norm(mod,axis=1)))
                for width in (1,3,10):
                    ll,ess,err,raw=evidence(d,mod,width);info[f'untruncated_log_overlap_{width}kpc']=raw;info[f'log_ratio_{width}kpc']=ll;info[f'ESS_{width}kpc']=ess;info[f'split_logratio_gap_{width}kpc']=err
                if (q==1 or name=='Newton') and np.max(abs(mod))>1e-11:raise ValueError('equal-acceleration classical control failed')
                rows.append(info);print(name,case,q,round(info['parallel_median'],2),round(info['log_ratio_3kpc'],2),flush=True)
    with (out/f'encounter_{args.draws}_{args.steps}.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n');w.writeheader();w.writerows(rows)


if __name__=='__main__':main()
