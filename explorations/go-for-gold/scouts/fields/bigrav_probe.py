"""Probe: does an extra massless-graviton pole P0/q^2 (same for all helicities, equivalence principle) rescue the massive graviton?
Contact terms kept at their dRGT values, so this is only indicative. Needs q>=qmin. Massless pole regulated as P0/(q^2+0.01); b<=60; q grid resolves all oscillations."""
import numpy as np,lp
lp.bs=np.concatenate([lp.bs,np.arange(25.5,60,.5)])
from coeffs import F;from scipy.optimize import linprog;from scipy.special import j0
def feas(c3,delta,P0,qm,qmin=.5,nq=None,hs=((0,0),(0,1),(1,1))):
    nq=nq or int(12+60*qm/np.pi*1.3)
    qq=qmin+(qm-qmin)*np.sin(np.pi/2*np.arange(nq)/(nq-1));t=-qq**2;J=j0(np.outer(qq,lp.bs));nb=len(lp.bs);n=len(hs)*nb+1;Au=[];bu=[]
    for i,h in enumerate(hs):
        b,d=lp.chan(h,F,c3);p0,d0=lp.ev(b,t)+P0/(qq**2+.01),lp.ev(d,t);n0,nd=lp.ev(b,0.),lp.ev(d,0.)
        for sg in(1,-1):
            R=np.zeros((nq,n));R[:,i*nb:(i+1)*nb]=sg*J;R[:,-1]=-sg*d0-delta*nd;Au.append(R);bu.append(sg*p0+delta*n0)
    r=linprog(np.zeros(n),A_ub=np.vstack(Au),b_ub=np.concatenate(bu),bounds=[(0,None)]*(n-1)+[(-3,3)],method='highs');return r.status==0
from multiprocessing import Pool
def g(a):
    P0,qm=a;return a,[round(float(c),2) for c in np.arange(.0,.45,.05) if feas(c,.1,P0,qm)]
if __name__=="__main__":
    with Pool(4) as P:
        for a,r in P.imap(g,[(P0,q) for q in(8,16) for P0 in(0,3,30)]): print("qmax",a[1],"P0",a[0],"allowed c3 at 10% accuracy:",r,flush=True)
