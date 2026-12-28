import numpy as np
from math import pi, sqrt
from scipy.special import erf
exec(open('clock.py').read().split("q = 401")[0])
q=199; j=np.arange(q); F=np.exp(2j*pi*np.outer(j,j)/q)/sqrt(q); K=np.arange(1,200001,2).astype(float)
for ht in (3.0, pi, 3.6, 4.2):
    m=int(round(ht*q/(2*pi))); h=2*pi*m/q; zph=np.mod(-2*pi*j*m/q,2*pi)
    for S in (0.0,0.15,0.4):
        o1,o2=0.3,1.1
        gx=np.diag(fsm(2*pi*j/q+o1,S)); gz=(F*fsm(zph+o2,S))@F.conj().T
        A=np.diag(fsm(2*pi*j/q+o1,0)); B=(F*fsm(zph+o2,0))@F.conj().T
        Cp,Cm=A+B,A-B; Dp=3*Cp/4-Cp@Cp@Cp/16; Dm=3*Cm/4-Cm@Cm@Cm/16
        val=(np.trace(gx@(Dp+Dm))+np.trace(gz@(Dp-Dm))).real/q
        print(f"h={h:.4f} S={S}: matrices {val:.4f}; formula {(9*r_ser(S,K)-u_ser(h,S,K))/4:.4f}")
