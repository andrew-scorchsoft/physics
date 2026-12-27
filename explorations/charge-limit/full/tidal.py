# R_kk along the axis null ray, affine parameter: X = R_kk * (lam0-lam)^2 in units E=1; general: k^t=E e^{2s}/Q1, R_kk=(R_tt^+R_ss^)E^2 e^{2s}/Q1
import numpy as np, glob, sys
from hair import *
for f in sys.argv[1:]:
    P,u,a,q2=load(f); d,qa=P.diagx(u); s=P.s
    N2=qa[:,0,0]; M2=qa[:,1,0]; h=qa[:,5,0]; ph=d[:,-1,4]; phs=np.gradient(ph,s); hs=np.gradient(h,s)
    # on axis (w=1): matter null projection: 4 q^2 phi^2 A^2/|gtt| + 4 phi_s^2/M^2 ; E1 along s only -> electric part cancels
    T=4*q2*ph**2*h**2/N2+4*phs**2/M2
    # tidal: R_kk (E=1) = T e^{2s}/N2 ; scale invariant => T const, lam-lam0 = M N e^{-s} => C = T*M2
    print(f,'a=%.3f q/qW=%.4f'%(a,np.sqrt(q2)/P.D))
    for S in (2,4,6,8,10,11.5):
        if S>s[-2]: continue
        i=np.argmin(abs(s-S)); print('   s=%.2f phi=%.4g  T=%.4g  C=T*M^2=%.4g  R_kk/E^2=%.4g'%(s[i],ph[i],T[i],T[i]*M2[i],T[i]*np.exp(2*s[i])/N2[i]))
