"""Exact (Gaussian-integer arithmetic in complex128) verification of the reduced action, k=2,3,4,
 plus the one-parameter family v, plus literal printed couplings as a negative control."""
import numpy as np
from zm import *
rng=np.random.default_rng(7)
def susy(c,C):
    """r_chi=1; everything else follows"""
    r=dict(chi=1,a=-4*c['tt']/c['a'],w=2*c['m']/c['1'],wb=-2*c['m']/c['2'])
    f={'1':2*C/c['ll'],'2':C/2/c['ll'],'3':-r['a']/2/c['tt'],'4':r['wb']/c['m'],'5':r['w']/c['m']}
    return r,f
def coeffs(C,tag):
    # SWY gauge with psi^al=eps^{al be}psi_be for both chiralities (eps^{12}=1, eps^{dot1 dot2}=-1)
    c={'ll':C,'tt':1,'a':-1,'m':-2,'1':-1j,'2':-1j}
    if tag=='printed': c['m']=-2j
    if tag=='flipI1': c['tt']=-1
    return c
if __name__=='__main__':
  for tag in ('susy','printed','flipI1'):
    for k in (2,3,4):
        ix=Idx(k)
        for C in (1.0,2.0,8.0):
            if tag!='susy' and (k>2 or C>1): continue
            c=coeffs(C,tag); r,f=susy(c,C); m=[]
            for v in (0,2,-.5):
                B=rnd(k,rng,2); L,Q=linear_terms(ix,c,f,r,C,B,sx=-1,v=v); m.append((np.abs(L+Q).max(),np.abs(L).max()))
            cu=[cubic(ix,c,r,xi) for xi in ((0,1) if k<4 else (0,))]if C==1 else '-'
            print(tag,'k',k,'C',C,'bilinear(v=0,2,-.5) residual/size',m,'cubic',cu,'I1/C',c['ll']*c['tt']/c['a']**2/C,'I2/C',c['ll']*c['m']/c['1']/c['2']/C,flush=True)
