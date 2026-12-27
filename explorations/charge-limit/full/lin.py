# scalar threshold charge on smooth a/sqrt(1+r^2) backgrounds, versus box size in log rho
import numpy as np, sys, time
from sol import *
nw,ns,s0,s1=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]); av=[float(x) for x in sys.argv[5].split(',')]
P=Prob(nw=nw,ns=ns,s0=s0,s1=s1,n=1.); u=P.vac(); O=Prob(nw=nw,ns=1); v=O.vac(); P.rows=None
h=P.s[1]-P.s[0]; store={}
for a in av:
    u,ok=P.newton(u,a,0.,hair=False,tol=1e-8); v,ok2=O.newton(v,a,0.,hair=False); store[a]=u.copy()
    print('a=%.4f'%a,ok,ok2,'IR mismatch at end',np.abs(u[-1]-v[0]).max(),flush=True)
    for D in (2.,4.,6.):
        L=Prob(nw=nw,ns=1,Dl=D); q1=np.sqrt(L.scalar_eig(v,lam=0.)[0][0])/D; qb=np.sqrt(L.scalar_eig(v,lam=.5)[0][0])/D
        out=[]
        for S in (8,12,16,20,24):
            k=int(round((S-s0)/h))+1
            if k>ns: continue
            B=Prob(nw=nw,ns=k,s0=s0,s1=P.s[k-1],n=1.,Dl=D); e,V=B.scalar_eig(u[:k],k=2,q2g=(qb*D)**2*.9,irb='D'); eN,_=B.scalar_eig(u[:k],k=2,q2g=(q1*D)**2*.95,irb='N')
            out.append((round(B.s[-1],1),np.round(np.sqrt(np.sort(e.real)[0])/D,5),np.round(np.sqrt(np.sort(eN.real)[0])/D,5)))
        # fit q^2(S)=q0^2+c/(S+b)^2 with last three Dirichlet values
        from scipy.optimize import fsolve
        S=np.array([o[0] for o in out[-3:]]); y=np.array([o[1] for o in out[-3:]])**2
        z,_,okf,_=fsolve(lambda p:p[0]+p[1]/(S+p[2])**2-y,[y[-1]*.98,1.,0.],full_output=True)
        print('  D=%g scale-inv: q1=%.5f qBF=%.5f | smooth box (S,Dirichlet,Neumann): %s | extrap Dirichlet %.5f (%d)'%(D,q1,qb,out,np.sqrt(abs(z[0])),okf),flush=True)
np.savez('bgn1_long.npz',a=list(store),u=list(store.values()),par=[1,nw,ns,s0,s1])
