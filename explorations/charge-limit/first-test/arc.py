# pseudo-arclength continuation in (B0,h0,f0) with fixed q,D
import sys,numpy as np,time
from hair import *
from pc import lam
from scipy.optimize import brentq,least_squares
D=float(sys.argv[1]);qr=float(sys.argv[2]);Y=float(sys.argv[3]);T=float(sys.argv[4]);q=qr*D
g=lambda r:(lambda t:t[1]-q*q*t[0])(lam(r,D,50))
rs=np.linspace(.36,.99,60); gs=[g(r) for r in rs]; st=[brentq(g,rs[i],rs[i+1]) for i in range(59) if gs[i]*gs[i+1]<0]
r=st[-1];Q=np.sqrt(r**2*(1+2*r-3*r**2)); P=[np.array([r**2,Q/r,1e-4])]
s=root(lambda z:res(z,.01,q,D,Y),P[0][:2],tol=1e-11); P.append(np.array([*s.x,.01])); ds=.01;t0=time.time();k=0
print('bif a',Q)
def fmt(p,tag=''):
    v=shoot(p[0],p[1],p[2],q,D,Y)[0]; a=aval(p[:2],p[2],q,D,Y); c=con(*v,q,D*(D-3)); print(f'D={D} q/qW={qr} f0={p[2]:.4f} B0={p[0]:.4f} h0={p[1]:.4f} a={a:.5f} con={abs(c[1]):.1e} res={np.abs(res(p[:2],p[2],q,D,Y)).max():.1e} {tag}',flush=True); return a
while time.time()-t0<T:
    d=P[-1]-P[-2]; d/=np.linalg.norm(d); gu=P[-1]+ds*d
    def G(z): return np.append(res(z[:2],z[2],q,D,Y),d@(z-gu))
    s=root(G,gu,tol=1e-11)
    n=s.x-P[-1]
    if np.abs(s.fun).max()<1e-7 and (n@d)/np.linalg.norm(n)>.95:
        P.append(s.x);k+=1;ds=min(ds*1.4,.04)
        if k%int(sys.argv[5])==0:
            a=fmt(s.x)
            if a>float(sys.argv[6]): break
            if len(sys.argv)<8: Y=max(Y,np.log(max(a,1))+float(sys.argv[3]))
    else:
        ds/=2
        if ds<1e-7: fmt(P[-1],'stuck');break
fmt(P[-1],'end')
