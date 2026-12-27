import sys,numpy as np,time
from hair import *
from pc import lam
from scipy.optimize import brentq
T=550;D=float(sys.argv[1]);Y0=float(sys.argv[2]); amax=float(sys.argv[3])
for qr in map(float,sys.argv[4:]):
    q=qr*D; g=lambda r:(lambda t:t[1]-q*q*t[0])(lam(r,D,50))
    rs=np.linspace(.36,.99,60); gs=[g(r) for r in rs]; st=[brentq(g,rs[i],rs[i+1]) for i in range(59) if gs[i]*gs[i+1]<0]
    if not st: print(qr,'no bif'); continue
    r=st[-1];Q=np.sqrt(r**2*(1+2*r-3*r**2)); p=np.array([r**2,Q/r]);hist=[(0.,p)];df=.02;t0=time.time();f0=0.;a=Q;mx=Q;Y=Y0;why='time'
    aa=[Q]
    while time.time()-t0<float(T/len(sys.argv[4:])):
        f=f0+df
        if len(hist)>=3:
            (x0,p0),(x1,p1),(x2,p2)=hist[-3:]
            L=lambda x:p0*(x-x1)*(x-x2)/(x0-x1)/(x0-x2)+p1*(x-x0)*(x-x2)/(x1-x0)/(x1-x2)+p2*(x-x0)*(x-x1)/(x2-x0)/(x2-x1)
            guess=L(f)
        elif len(hist)==2: guess=p+(p-hist[-2][1])*df/(hist[-1][0]-hist[-2][0])
        else: guess=p
        s=root(res,guess,args=(f,q,D,Y),tol=1e-11)
        if np.abs(s.fun).max()<1e-6 and s.x[1]>0:
            p=s.x;f0=f;hist.append((f,p));a=aval(p,f,q,D,Y);aa.append(a);Y=max(Y0,np.log(max(a,1))+4.5)
            df=min(df*1.3,.06)
            if a>amax: why='amax';break
        else:
            df/=2
            if df<1e-5: why='stuck';break
    b0,h0=p; # check with Y+0.5, constraint
    try:
        s2=root(res,p,args=(f0,q,D,Y+.7),tol=1e-11); a2=aval(s2.x,f0,q,D,Y+.7) if np.abs(s2.fun).max()<1e-5 else None
        v=shoot(b0,h0,f0,q,D,Y)[0]; c=con(*v,q,D*(D-3))
    except Exception as e: a2=c=str(e)
    print(f'D={D} q/qW={qr} bif a={Q:.4f} -> stop {why} f0={f0:.4f} B0={b0:.4f} h0={h0:.4f} a={a:.4f} maxa={max(aa):.4f} n={len(aa)} | a(Y+.7)={a2} con={c}',flush=True)
