"""Referee 3. Webs. D=4 link rule, density rho.
patch: W0 = a + i Delta/2 + L L^T/4a (PROOF.md, Theorem 3a) against the mended state W1 = C J_+ C^T, C C^T = 2 Re W0, J = C^-1 (i Delta) C^-T,
       against the SJ state of the same region and against Bunch-Davies 1/(8 pi^2 (1-Z)).
slab:  own SJ code for the global slab (conformal coordinates, complex Hermitian eigenproblem), against the continuum slab formula."""
import os,sys
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from math import pi,sqrt
from scipy.linalg import eigh,cholesky,solve_triangular
def links(C):
    C=C.astype(np.float32); return (C>0)&((C@C)<.5)
def pos(A):                       # positive part of the Hermitian matrix i A, A real antisymmetric
    w,V=eigh(1j*A,check_finite=False,overwrite_a=True); k=w>0; V=V[:,k]*np.sqrt(w[k]); return V@V.conj().T
def patch(rho,e1,e0,Rm,rng):
    n=rng.poisson(rho*4*pi/3*Rm**3*(e1**-3-e0**-3)/3); u=rng.random(n); e=(e1**-3-u*(e1**-3-e0**-3))**(-1/3); e=np.sort(e)[::-1]
    d=rng.normal(size=(n,3)); d/=np.linalg.norm(d,axis=1)[:,None]; p=d*(Rm*rng.random(n)**(1/3))[:,None]
    return e,p
def geom(e,p):
    r2=((p[:,None]-p[None])**2).sum(2); q=(e[:,None]-e[None])**2-r2; return np.triu(q>0,1),1+q/(2*e[:,None]*e[None])
def states(e,p,rho,a):
    C,Z=geom(e,p); k=sqrt(rho)/(2*pi*sqrt(6)); L=k*links(C); D=L-L.T; Lp=-L.T       # Lp[x,y] non-zero for y earlier
    R=a*np.eye(len(e))+Lp@Lp.T/(4*a); c=cholesky(2*R,lower=True); J=solve_triangular(c,solve_triangular(c,D,lower=True).T,lower=True).T; J=(J-J.T)/2
    W1=c@pos(J)@c.T; assert abs(W1.imag-D/2).max()<1e-8
    return Z,R,W1.real,D
def table(Z,sel,Ws,edges,name):
    q=np.ix_(sel,sel); iu=np.triu_indices(len(sel),1); z=Z[q][iu]; b=[]
    for lo,hi in edges:
        k=(z>=lo)&(z<hi); b.append([k.sum(),(1/(8*pi**2*(1-z[k]))).mean() if k.any() else np.nan]+[W[q][iu][k].mean() if k.any() else np.nan for W in Ws])
    return np.array(b)
E_=[(-20,-6),(-6,-2),(-2,0),(0,.5),(.5,.8),(1.3,2),(2,4)]
if __name__=="__main__":
    rng=np.random.default_rng(31)
    if sys.argv[1]=="patch":
        rho=float(sys.argv[2]); fa=float(sys.argv[3]); e1,e0,Rm=map(float,sys.argv[4:7]); webs=int(sys.argv[7]); m=float(sys.argv[8])*rho/(24*pi**2); a=fa*sqrt(m)/2
        T=0; dg=[]
        for _ in range(webs):
            e,p=patch(rho,e1,e0,Rm,rng); Z,R,W1,D=states(e,p,rho,a); S=pos(D).real
            inn=np.flatnonzero((np.linalg.norm(p,axis=1)<Rm/2)&(e>e1*1.0)&(e<(e1*e0)**.5)); assert (np.diag(W1)<=np.diag(R)+1e-9).all()
            t=table(Z,inn,(R,W1,S),E_,""); t[:,1:]*=t[:,:1]; T=T+np.nan_to_num(t); g=[np.diag(M)[inn].mean() for M in (R,W1,S)]+[np.diag(S)[np.argsort((p**2).sum(1)+(e-(e1*e0)**.5)**2)[:20]].mean()]; dg.append(g)
        print(f"rho={rho} a={fa}*sqrt(m)/2={a:.3f} region eta -{e0}..-{e1}, r<{Rm}, about {len(e)} points, {webs} webs, inner {len(inn)}; b=rho/2a={rho/2/a:.1f}")
        print("  W(x,x) mean in the inner part: Theorem 3 state %.3f | mended %.3f | SJ of region %.3f"%tuple(np.mean(dg,0)[:3]))
        print("  Z range | pairs | Bunch-Davies | Theorem 3 state | mended | SJ of region")
        for (lo,hi),r in zip(E_,T): print(f"  {lo}..{hi} | {r[0]:.0f} | "+" | ".join(f"{v/max(r[0],1):+.4f}" for v in r[1:]))
    if sys.argv[1]=="slab":
        from continuum import slabW
        rho,T_=map(float,sys.argv[2:4]); webs=int(sys.argv[4]); X=np.tan(T_); res=[]
        for _ in range(webs):
            g=np.linspace(-T_,T_,40001); f=np.cos(g)**-4.; c=np.concatenate([[0],np.cumsum((f[1:]+f[:-1])/2*np.diff(g))]); n=rng.poisson(rho*2*pi**2*c[-1])
            t=np.sort(np.interp(rng.random(n)*c[-1],c,g)); v=rng.normal(size=(n,4)); v/=np.linalg.norm(v,axis=1)[:,None]
            G=np.clip(v@v.T,-1,1); th=np.arccos(G); C=np.triu(t[None]-t[:,None]>th,1); L=links(C); D=sqrt(rho)/(2*pi*sqrt(6))*(L.astype(float)-L.T); W=pos(D).real
            Z=(G-np.outer(np.sin(t),np.sin(t)))/np.outer(np.cos(t),np.cos(t))
            iu=np.triu_indices(n,1); z=Z[iu]; w=W[iu]; ok=(z>np.cos(1))&(z<np.cos(.5)); inn=(abs(t[iu[0]])<.8)&(abs(t[iu[1]])<.8)
            row=[n,np.diag(W).mean(),np.diag(W)[abs(t)<.4].mean(),w[ok].mean(),w[ok&inn].mean()]
            for s in (ok,ok&inn):
                k=rng.choice(np.flatnonzero(s),min(1500,s.sum()),replace=False); row.append(slabW(T_,t[iu[0][k]],t[iu[1][k]],th[iu][k],.03).mean()); 
            res.append(row)
        r=np.array(res); m,s=r.mean(0),r.std(0,ddof=1)/sqrt(webs) if webs>1 else 0*r[0]
        print(f"slab rho={rho} T={T_} N={m[0]:.0f}, {webs} webs: mean W(x,x) {m[1]:.4f}+-{s[1]:.4f}, |t|<0.4 {m[2]:.4f}+-{s[2]:.4f}; Re W at spacelike distance 0.5-1: whole slab {m[3]:.4f}+-{s[3]:.4f} (continuum SJ {m[5]:.4f}), both |t|<0.8 {m[4]:.4f}+-{s[4]:.4f} (continuum SJ {m[6]:.4f})",flush=True)
