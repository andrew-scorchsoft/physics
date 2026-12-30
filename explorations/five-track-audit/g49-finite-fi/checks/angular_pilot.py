"""Frozen angular importance pilot after exact trace and radial integration."""
import numpy as np
from scipy.special import gamma,hyp1f1,gammaln
from fast_trace_reduce import coefficients,tmod
from pathlib import Path
from math import pi
m=tmod.m
inds=tmod.inds
idx=np.setdiff1d(np.arange(44),inds)
a=np.array([17.,16.,15.])
# conditional Gaussian × real w Jacobian × sphere area × Γ radial measure
const=(2.**(-17))/(pi*gamma(19.))
vbase=np.array([.52]*12+[.063]*18+[.85]*8)
assert len(vbase)==38
def evaluate(y,var):
    theta=y/np.linalg.norm(y)
    x=np.zeros(44);x[idx]=theta
    xx,sig,S,W2=tmod.center(x)
    p,fallback=coefficients(xx,sig)
    # inverse relative density of normalised elliptical normal on S^37
    log_r=0.5*np.sum(np.log(var))+19.*np.log(np.sum(theta*theta/var))
    c=const*np.exp(log_r-3*np.log(W2)+gammaln(a)-a*np.log(S))*p
    _,_,w=m.split(xx)
    # trace moment vector directly from w spin indices; t2=|Tr W|²
    tv=np.array([np.einsum('di,de,ei->',w.conj(),tau,w).real for tau in [m.s1,m.s2,m.s3]])
    t2=np.dot(tv,tv);q=t2/(32*S)
    assert -1e-10<=q<=1+1e-10
    ins=np.sum(c*a*(a+1)*(4/15)*q*q)
    fi=[]
    for h in (4,8):
        z=h*h/32
        fi.append(np.sum(c*np.exp(-z)*hyp1f1(a,1.5,z*q)))
    return np.r_[np.sum(c),ins,fi,c,q,fallback]
def summarise(M):
    w=M[:,0].real; v=M[:,:4].real
    abs_ess=np.sum(abs(v),axis=0)**2/np.sum(v*v,axis=0)
    vals=v.mean(axis=0);errs=v.std(ddof=1,axis=0)/np.sqrt(len(v))
    return vals,errs,abs_ess,np.sum(M[:,8].real),M[:,7].real.min(),M[:,7].real.max(),np.sum(w)/np.sum(abs(w))
allm=[]
for label,var,seeds in [('base',vbase,range(49501410,49501414)),('broader-a',vbase*np.repeat([2.,1.,.7],[12,18,8]),range(49501420,49501424))]:
    ms=[]
    for seed in seeds:
        rng=np.random.default_rng(seed)
        mat=np.array([evaluate(y,var) for y in rng.normal(size=(192,38))*np.sqrt(var)])
        assert np.isfinite(mat).all()
        ms.append(mat);allm.append(mat)
        print(label,seed,'mean',*summarise(mat)[:3], 'fallback/Q/sign',summarise(mat)[3:],flush=True)
    z=np.concatenate(ms); vals,errs,ess,*meta=summarise(z)
    print(label,'pooled',len(z),'mean',vals,'pathSE',errs,'ESS',ess,'seedSE',np.std([q[:,:4].real.mean(axis=0) for q in ms],axis=0,ddof=1)/2,'fallback/Q/sign',meta,flush=True)
z=np.concatenate(allm)
vals,errs,ess,*meta=summarise(z)
print('pooled all',len(z),'mean',vals,'pathSE',errs,'ESS',ess,'seedSE',np.std([q[:,:4].real.mean(axis=0) for q in allm],axis=0,ddof=1)/np.sqrt(8),'fallback/Q/sign',meta)
print('columns Z0, Z_inserted, Z(h=4), Z(h=8); absolute weights mean',np.mean(np.abs(z[:,:4]),axis=0))
print('weighted ratio estimates',vals[1:]/vals[0], 'imaginary residual sum',np.abs(z[:,:4].imag).sum(axis=0))
print('sector contributions average',z[:,4:7].mean(axis=0))
np.savez(Path('angular-pilot.npz'),**{f'seed{i}':a for i,a in enumerate(allm)})
