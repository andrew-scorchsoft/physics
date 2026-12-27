"""PROOF.md sees H1/(n delta) -> 0.5 at the corner. From the h equation, the corner rate is T1 cos^2t/(a P q). Is that exactly 1/2 along the core curve?"""
from explore import core,aux
import numpy as np
for s,x in((1.,1/3),(1.,.2),(.5,1/3),(1.,.6)):
    c=core(s,x); X=np.linspace(-3,c.t[-1]-.02,8); v,y,t=c.sol(X)[:3]; q,a,n,P,N,r,rn,ra,T1,T0=aux(v,y,t,y/x,s); print(s,round(x,3),np.round(T1/(a*P*q),6))
