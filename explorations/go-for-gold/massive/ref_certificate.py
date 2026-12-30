"""Hand-checkable certificate. Only input from unitarity: -k<=J0<=1 with k=0.4028, so for each helicity pair h
   U_h=(1+delta)A_h(0)-A_h(-T)>=0  and  L_h=(k+delta)A_h(0)+A_h(-T)>=0.
Weights w>=0 on U_00, L_0+, L_++ chosen so d5 cancels and the sum is a quadratic in c3 that is negative everywhere: contradiction."""
import numpy as np, sympy as sp, sys
from fractions import Fraction as Fr
k=.40276
C={'00':[[4,-22/9,1/6],[-24,68/3,-2/3],[36,-40,6],[0,32/3,32/3]],'0+':[[5/2,-29/48,1/96],[-27/2,7,1/4],[18,-9,3/2],[0,8,4]],
   '++':[[25/16,-11/16,9/64],[-15/2,15/2,-9/8],[9,-12,9/4],[0,6,0]]}
C={h:np.array(v) for h,v in C.items()}
A=lambda h,t:C[h]@np.array([1/(1-t),1,t])            # coefficients of (1,c3,c3^2,d5)
def rows(T,d): return (1+d)*A('00',0)-A('00',-T),(k+d)*A('0+',0)+A('0+',-T),(k+d)*A('++',0)+A('++',-T)
def best(T,d):
    """most negative value of max_c3 (sum)/norm over w3; w2 fixed by d5 cancellation"""
    U,L1,L2=rows(T,d);b=(np.inf,)
    for w3 in np.concatenate([[0],np.geomspace(.01,1e3,4000)]):
        w2=-(U[3]+w3*L2[3])/L1[3]
        if w2<0: continue
        S=U+w2*L1+w3*L2
        if S[2]<0: m=S[0]-S[1]**2/4/S[2]; b=min(b,(m/(1+w2+w3),w2,w3,m)+tuple(S))
    return b
if __name__=="__main__":
    for T in(25,28,30,32,36,40,49,64,100,144,400):
        if best(T,0)[0]>0: print("T=%d: no certificate of this simple kind"%T);continue
        lo,hi=0,1000.
        for _ in range(40):
            m=(lo+hi)/2;lo,hi=(m,hi) if best(T,m)[0]<0 else (lo,m)
        b=best(T,0);print("T=%d: excluded; certificate survives up to delta=%.4f ; w=(1,%.3f,%.3f), max over c3 = %.3f"%(T,lo,b[1],b[2],b[3]))
