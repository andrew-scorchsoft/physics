"""SU(N) at larger N; holes r<=R only (weights N^-r); kernel cross-check at N=12"""
from closedSU import *
import closedSU
for k,y,Ns in ((1,'0.3',(12,24,48)),(2,'0.3',(12,24,48))):
    for N in Ns:
        ctx.prec=300+6*N; t=time.time()
        c=Cr(k,N,y); w=[(arb(-1)/N)**r for r in range(N+1)]
        su=(sum((a*b for a,b in zip(c,w)),acb(0))/sum(w,arb(0))).real
        print(k,y,N,'U',c[0].real.str(14,radius=False),'SU',su.str(14,radius=False),'C^(1)',c[1].real.str(8,radius=False),'C^(2)',c[2].real.str(8,radius=False),round(time.time()-t,1),flush=True)
