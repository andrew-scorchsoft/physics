"""Checks of avg.py. (1) Gravity 13's published error of the count term. (2) exact kernels through the same code must give the true wave.
(3) massless residue A of the averaged kernel: kb^(t;q=0) -> A t."""
import numpy as np
from avg import *
print("(1) max |E f(N) - f(tau)| / (m^2/8pi), rho=1; Gravity 13 says 0.009 at m l=0.3 and 0.09 at 1")
for m in (.3,1.):
    s=np.linspace(0,30,6001); e=max(abs(fbar(C*x**4,m*m,1.)-float(fcount(C*x**4,m*m,1.))) for x in s[::3])
    print("   ",m, e/(m*m/8/np.pi))
print("(2) exact kernels in the frozen march, T=12: rms error/true")
class Ex(Kernels):
    def __init__(s,T,mus): s.mus=mus; s.sp=[lambda x,mu=mu: np.sqrt(mu)*j1(np.sqrt(mu)*np.maximum(x,1e-9))/(4*np.pi*np.maximum(x,1e-9)) for mu in mus]
    def link(s,t,q): return sinq(q,t)
T=12.
for dt in (.04,.02):
    t=np.arange(int(T/dt)+1)*dt; nodes=cheb(1,2,9); K=Ex(T,nodes)
    for q in (0.,1.):
        l,Kn=K.modes(t,q)
        for nm,f in (('const',lambda x:1.),('drift',lambda x:1+x/T)):
            mu=np.array([f(x) for x in t]); tr=true_wave(t,f,q,None); fr,st,fx=march(t,mu,l,Kn,nodes,None)
            r=lambda z:np.sqrt(np.mean((z-tr)**2)/np.mean(tr**2)); print("   dt",dt,"q",q,nm,"frozen %.1e step %.1e fixed %.1e"%(r(fr),r(st),r(fx)))
print("(3) massless residue A(m l), and A/(m l)^4")
for ml in (1.414,1.,.8,.6,.5,.4,.3,.2):
    # A = 1 - 4 pi int s fbar ds = 1-(pi/sqrt(c)) sum_n Gamma(n+1/2)/n! f(n), rho=1. Summed against the exact integral of n^-1/2 f(n) =: 1
    # with v=sqrt(n): sum minus integral converges fast when damped. exp(-eps n) and extrapolate.
    vals=[]
    for k in (40.,80.):
        N=int(40*(k/ml)**2) if False else int(2e6)
        n=np.arange(N,dtype=float); f=fcount(n,ml*ml,1.)
        eps=(ml/k)**4
        damp=np.exp(-eps*n*0)
        w=np.exp(gammaln(n+.5)-gammaln(n+1))
        # smooth cut of the oscillating tail in tau
        tau=(24*n/np.pi)**.25; tm=tau[-1]; cut=np.where(tau<tm/2,1,np.cos(np.pi*(tau/tm-.5))**2)
        S=np.pi/np.sqrt(C)*np.sum(w*f*cut)
        s=np.linspace(0,tm,400001); sc=np.where(s<tm/2,1,np.cos(np.pi*(s/tm-.5))**2); I=np.trapezoid(ml*j1(ml*s)*sc,s)
        vals.append(I-S); break
    print(f"    ml={ml:5.3f}  A={vals[0]:+.5f}  A/ml^4={vals[0]/ml**4:+.4f}   I={I:.4f}")
