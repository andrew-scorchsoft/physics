"""Referee 3: how far does the factor move if the no-loss contrast itself is uncertain? Uses the experiment's stated 1-sigma
inputs (alpha 4.5+-0.5 A^3/atom, P1=62+-2, P2=15.2+-0.3, P3=68+-2 mW, waists +-50 um) and the raw fringe V=0.10+-0.01."""
import referee3_factor as f
import numpy as np
from scipy.optimize import brentq
rng=np.random.default_rng(1); MM,VV=np.meshgrid(np.linspace(143,197,17)*f.kDa,160+10*np.linspace(-3,3,15),indexing="ij")
W=np.exp(-((VV-160)/10)**2/2); ex=f.E1(MM,VV); out=[]; V0=[]
for i in range(3000):
    n=rng.normal(size=7)
    f.P1,f.P2,f.P3=.062+.002*n[0],.0152+.0003*n[1],.068+.002*n[2]; f.w1,f.w2=620e-6+50e-6*n[3],575e-6+50e-6*n[4]
    S1,S0=f.Tcoef(MM,VV,4.5+.5*n[5]); A=W*S1; V=2*abs(A.sum())/(W*S0).sum(); r=(.10+.01*n[6])/V; V0.append(V)
    out.append(1e9 if r>=1 else f.fac(np.exp(brentq(lambda x:(A*np.exp(-np.exp(x)*ex)).sum()/A.sum()-r,np.log(1e55),np.log(1e69)))))
print("no-loss contrast 16/50/84%%: %.3f %.3f %.3f"%tuple(np.percentile(V0,[16,50,84])))
print("factor if ALL missing contrast is gravity, 5/16/50%%: %.0f %.0f %.0f"%tuple(np.percentile(out,[5,16,50])))
