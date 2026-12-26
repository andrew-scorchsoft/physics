# Excursion bound: delta >= (d/lam^2)(1+w_h/2n) exp(-sqrt(2d/n) L)/(1+Umax+/(nd)); lam=d/(4 pi T b_h)
import numpy as np
from t2 import GR
from fin import FN,test
from dp4 import Fam
def rep(name,n,delta,lam,wh,L,Up):
    d=n+1; B=(d/lam**2)*(1+wh/(2*n))*np.exp(-np.sqrt(2*d/n)*L)/(1+Up/(n*d)); print('%-34s delta %.4g  lower bound %.4g ratio %.3g %s'%(name,delta,B,delta/B,'VIOLATED -> E unbounded below' if B>delta else ''))
for a in(.1,1,3,10,100):
    # w_h=(Q2 bh^{n-1}K)/(C q)
    y,q,f,C,C0,Q2=GR(a); d=3; dl=C[-1]/q[-1]; K=(1+a)**-.5; wh=Q2*K/(C[-1]*q[-1]); rep('GR a=%g'%a,2,dl,3/C[-1],wh,np.sqrt(3)/2*np.log(1+a),0)
for n,ep,z in[(2,0,1),(2,0,4),(2,.4,10),(4,.4,6),(4,.4,12),(4,.4,20),(4,.4,30),(4,.02,10),(4,.1,15),(5,.4,10)]:
    F=Fam(n,z,ep); d=n+1; dl=F.delta(); Ch=F.C0/(1+z)*F.bh**d; w=(n-1)*z/(1+z); Up=max(0,F.U(np.linspace(0,F.phh,500)).max()); rep('N=inf n%d eps%g z%g'%(n,ep,z),n,dl,d/Ch,w,F.phh,Up)
for k,lb,ep in[(.5,1,.1),(.5,3,.1),(.5,4,.1),(.5,8,.1),(2,2,.1),(2,3,.1),(2,4,.1),(2,8,.1),(.2,10,.1)]:
    n=4;d=5;N=1+(d+k)/((n-1)*(1-ep)); F=FN(n,N,np.exp(lb),ep); dl=F.delta(); H=1/F.C1(F.bh); B=F.bh**3; w=(H-1)*3/(1+B); Up=max(0,F.U(np.linspace(0,F.phh,500)).max()); rep('k=%g ln bh=%g H=%.3f'%(k,lb,H),n,dl,d/(F.C0/H*F.bh**d),w,F.phh,Up)
