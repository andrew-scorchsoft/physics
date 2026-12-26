#!/usr/bin/env python3
"""Planck 2018 Plik-lite TTTEEE, Commander TT and SimAll EE in their released units."""
from pathlib import Path
import numpy as np
from scipy.interpolate import InterpolatedUnivariateSpline
from scipy.linalg import cholesky,solve_triangular


class Planck:
    def __init__(self,source=None):
        self.v=dict(np.load(source or Path(__file__).with_name('planck2018.npz')));v=self.v
        cov=np.zeros((613,613));ix=np.tril_indices(613);cov[ix]=v['cov_lower'];cov[(ix[1],ix[0])]=cov[ix]
        self.L=cholesky(cov,lower=True);self.cov=cov;self.iT=np.linalg.inv(v['cov']);self.spl=[];self.ds=[];self.bounds=[]
        for x,y in zip(v['cl2x_1'].T,v['cl2x_2'].T):
            spl=InterpolatedUnivariateSpline(x,y);self.spl.append(spl);self.ds.append(spl.derivative())
            self.bounds.append((x[np.flatnonzero(abs(y+5)>=1e-4)[0]+2],x[np.flatnonzero(abs(y-5)>=1e-4)[-1]-2]))
        self.bounds=np.array(self.bounds);self.offset=self.lowt(v['mu_sigma']);self.J=np.arange(28)
        ell=np.arange(30,2509);self.binweights=v['weights']*2*np.pi/(ell*(ell+1));self.lo=v['blmin'];self.hi=v['blmax']
        if np.any(self.lo[1:]!=self.hi[:-1]+1) or self.hi[-1]!=2478:raise ValueError('windows overlap or omit multipoles')
        ref=self.compress(v['reference_Dl']);self.test_loglike=-.5*self.costs(ref)[0]
        if abs(self.test_loglike+291.33481235418)>1e-7:raise ValueError('published high-ell control failed')

    def lowt(self,t):
        if np.any(t<self.bounds[:,0]) or np.any(t>self.bounds[:,1]):return -np.inf
        x=np.array([s(y) for s,y in zip(self.spl,t)])-self.v['mu'];ds=np.array([s(y) for s,y in zip(self.ds,t)])
        if np.min(ds)<=0:return -np.inf
        return float(-.5*x@self.iT@x+np.log(ds).sum())

    def compress(self,dl):
        # Input rows l=2..2508, columns TT, TE, EE in D_l in microkelvin^2.
        if dl.shape[0]<2507 or dl.shape[1]!=3:raise ValueError('need D_l TT/TE/EE, l=2..2508')
        bins=np.add.reduceat(dl[28:2507]*self.binweights[:,None],self.lo,axis=0)
        return np.r_[bins[:,0],bins[:199,1],bins[:199,2],dl[:28,0],dl[:28,2]]

    def costs(self,vec,cal=1.,continuous=False):
        v=vec/cal**2; difference=solve_triangular(self.L,self.v['data']-v[:613],lower=True,check_finite=False)
        tt=-2*(self.lowt(v[613:641])-self.offset);e=v[641:]/.0001; idx=np.floor(e).astype(int)
        table=self.v['EE_prob']
        if np.any(idx<0) or np.any(idx>=len(table)):return np.full(4,np.inf)
        val=table[idx,self.J]
        if continuous:val=val+(e-idx)*(table[np.minimum(idx+1,len(table)-1),self.J]-val)
        return np.array([difference@difference,tt,-2*val.sum(),((cal-1)/.0025)**2])

    def channel_chi2(self,vec,cal=1.):
        diff=self.v['data']-vec[:613]/cal**2;out=[]
        for s in (slice(0,215),slice(215,414),slice(414,613)):
            L=cholesky(self.cov[s,s],lower=True);y=solve_triangular(L,diff[s],lower=True);out.append(float(y@y))
        return out


def read_class(path):
    d=np.loadtxt(path);return d[:,[1,3,2]]*(2.7255e6)**2


if __name__=='__main__':
    import sys
    p=Planck();print('published control logL',p.test_loglike)
    for name in sys.argv[1:]:
        d=p.compress(read_class(name));print(name,p.costs(d),p.costs(d).sum(),p.channel_chi2(d))
