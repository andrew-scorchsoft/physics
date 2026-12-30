"""Couplings left by -k A(0)<=A(t)<=A(0) for -T<=t<=0, five helicity pairs, exact tree dRGT, m^2 << s0.
k=1 needs only |d^J|<=1 (the 2304.02550 bound); k=.4028 needs the Bessel limit s0>>|t|."""
import numpy as np; from ref_certificate import C
C=dict(C);C['02']=np.array([[2,-1/3,0],[-6,2,0],[0,0,0],[0,0,0.]]);C['12']=np.array([[5/4,0,0],[-3,0,0],[0,0,0],[0,0,0.]])
c,d=np.meshgrid(np.arange(0,.36,.002),np.arange(-.07,.05,.0002),indexing='ij')
def A(h,t): v=C[h]@np.array([1/(1-t),1,t]);return v[0]+c*v[1]+c*c*v[2]+d*v[3]
for k in(1.,.4028):
    for T in(4,10,20,40,46,50,60,70,76,80,86):
        ok=np.ones_like(c,bool)
        for h in C:
            A0=A(h,0);ok&=A0>0
            for t in np.linspace(.04,1,16)*T: ok&=(A(h,-t)<=A0)&(A(h,-t)>=-k*A0)
        print("k=%.2f |t|<=%d:"%(k,T),"none" if not ok.any() else "c3 %.3f..%.3f  d5 %.4f..%.4f"%(c[ok].min(),c[ok].max(),d[ok].min(),d[ok].max()),flush=True)
        if not ok.any(): break
