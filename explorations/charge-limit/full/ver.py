# pure Einstein-Maxwell-scalar residual with reference = the solution itself (so xi=0 identically), on the solve grid and off-grid
from hair2 import *
import sys
for f in sys.argv[1:]:
    P,u,a,q2=load(f); P.setref(u); R,_=P.pt(u,q2); r=np.abs(R[3:-3,1:]).max((0,1)); print(f,'on-grid',np.array2string(r,precision=1),end=' ')
    X=Prob(nw=P.nw+5,ns=P.ns+11,s0=P.s[0],s1=P.s[-1],n=P.n,Dl=P.D,kap=P.kap,ir=P.ir,sc=P.sc,L=P.L); v=regrid(P,u,X); X.setref(v); R,_=X.pt(v,q2); print('off-grid',np.array2string(np.abs(R[6:-6,1:]).max((0,1)),precision=1),'rms',np.array2string(np.sqrt((R[6:-6,1:]**2).mean((0,1))),precision=1))
