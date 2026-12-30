"""Energy identity (5) with two centres in signature (2,m), f=0, for several positive planes Q; rank-one charges with (w,w)>0, null, and rank two."""
import numpy as np
from ref_common import *
rng=np.random.default_rng(3); gl,gw=np.polynomial.legendre.leggauss(70)
def integral(G,h,R,f,Q,z):
    X=np.array([[0,0,0],[0,0,R]]); Gi=np.linalg.inv(Q.T@f@Q); P=Gi@Q.T@f; tot=0
    for c in (0,1):
        for up in (0,1):
            ct=(gl+1)/2 if up else (gl-1)/2; tau=(gl+1)/2; C,A=np.meshgrid(ct,tau,indexing='ij'); W=np.outer(gw/2,gw/2)
            s=np.maximum(2*C/R,0)+A/(1-A)/R; W=W/(1-A)**2/R; rho=1/s; W=W*rho**4*2*np.pi          # rho^2 d rho = rho^4 ds
            sg=1 if c==0 else -1; st=np.sqrt(1-C**2); n=np.stack([st,0*C,sg*C],-1); p=X[c]+rho[...,None]*n
            H=fieldH(G,h,X,p); d=[p-x for x in X]; r=[np.linalg.norm(v,axis=-1) for v in d]; d1=[-v/q[...,None]**3 for v,q in zip(d,r)]
            psi=[G[a]@z[a] for a in (0,1)]; P0=sum(psi[a]/r[a][...,None] for a in (0,1))
            dH=sum(np.einsum('...k,ai->...kai',d1[a],G[a]) for a in (0,1)); dP=sum(np.einsum('...k,a->...ka',d1[a],psi[a]) for a in (0,1))
            Hp=np.linalg.inv(np.einsum('ca,...ai->...ci',P,H)); ze=np.einsum('...ic,ca,...a->...i',Hp,P,P0)
            dHz=np.einsum('...kai,...i->...ka',dH,ze); dz=np.einsum('...ic,ca,...ka->...ki',Hp,P,dP-dHz)
            dchi=dHz+np.einsum('...ai,...ki->...ka',H,dz)-dP; S=Smat(H,f); w=omega(G,X,p,f)
            I=np.einsum('...ij,...ki,...kj->...',S,dz,dz)-2*(w*np.cross(dz[...,0],dz[...,1])).sum(-1)-np.einsum('...ka,ab,...kb->...',dchi,f,dchi)
            tot+=(W*I).sum(); minS=min(np.linalg.eigvalsh(S)[...,0].min(),1e9)
            if minS<=0: return None
    return tot
def planeQ(f,rng):
    while True:
        Q=rng.normal(size=(len(f),2))
        if np.linalg.eigvalsh(Q.T@f@Q)[0]>.05: return Q
def vec(f,rng,sign):
    while True:
        v=rng.normal(size=len(f)); q=v@f@v
        if sign>0 and q>.3: return v
        if sign==0:                                                    # null: rescale the negative part
            pos=v.copy(); pos[2:]=0; neg=v-pos; return pos+neg*np.sqrt(pos@f@pos/-(neg@f@neg))
for m in (2,4):   # m=3 and 5 also run once: same accuracy
    f=np.diag([1,1]+[-1]*m).astype(float)
    for kinds in ((1,1),(1,0),(0,0),(1,2)):
        worst=0; done=0; posit=0
        while done<4:
            G=[np.outer(vec(f,rng,k),rng.normal(size=2)) if k<2 else None for k in kinds]
            if kinds[1]==2:
                g=rng.normal(size=(m+2,2))*np.array([1.5,1.5]+[.4]*m)[:,None]
                if np.linalg.eigvalsh(T(g,g,f))[0]<=0: continue
                G[1]=g
            h=rng.normal(size=(m+2,2))*np.array([2,2]+[.3]*m)[:,None]; s=sy(G[0],G[1],f)
            # impose sy(G1+G2,h)=0 by a shift, then R=-sy12/sy(G1,h)
            K=G[0]+G[1]; E=np.array([sy(K,e.reshape(m+2,2),f) for e in np.eye(2*m+4)]); h=h-(sy(K,h,f)*E/(E@E)).reshape(m+2,2); R=-s/sy(G[0],h,f)
            if not .2<R<5 or np.linalg.eigvalsh(T(h,h,f))[0]<=.1: continue
            X=np.array([[0,0,0],[0,0,R]]); M,err=Mat(G,h,X,f); z=rng.normal(size=(2,2)); lhs=2*np.pi*z.ravel()@M@z.ravel()
            if min(np.linalg.eigvalsh(Smat(fieldH(G,h,X,probe(X,rng,20000,-4,2)),f))[:,0])<=1e-3: continue
            v=[integral(G,h,R,f,planeQ(f,rng),z) for _ in range(3)]
            if None in v: continue
            worst=max(worst,max(abs(q-lhs) for q in v)/abs(2*np.pi*np.abs(M).max()*(z**2).sum())); done+=1; posit+=least(G,M)>0
        print("signature (2,%d), kinds %s (1: (w,w)>0, 0: null, 2: rank two): worst relative error over 3 planes Q each %.1e; M positive %d/4"%(m,kinds,worst,posit),flush=True)
# weaker condition (N'): y = H_a ehat null but independent of w. S>0 is not needed for the identity, only an invertible H_+
import types
src=open(__file__).read().split("def planeQ")[0].replace("if minS<=0: return None","dt=np.linalg.det(np.einsum('ca,...ai->...ci',P,H)*np.minimum(rho,1)[...,None,None]**.5); lo.append(dt.min()); hi.append(dt.max())")
ns={}; exec(compile(src.replace('leggauss(70)','leggauss(80)'),'x','exec'),ns); n2={'lo':[],'hi':[]}; exec(compile(src.replace('leggauss(70)','leggauss(120)'),'x','exec'),n2); f=np.diag([1.,1,-1,-1,-1]); done=0; skipped=0; worst=0
while done<3:
    ns['lo']=[]; ns['hi']=[]
    w=vec(f,rng,1 if done%2 else 0); y=vec(f,rng,0); th=rng.random()*6.3; e,eh=np.array([np.cos(th),np.sin(th)]),np.array([-np.sin(th),np.cos(th)])
    b=rng.normal(size=5); A=np.array([w@f,y@f]); # move y onto w-perp and null: y = a + t b with a in w-perp
    N=np.linalg.svd((w@f)[None])[2][1:]; g=N@f@N.T; ev,U=np.linalg.eigh(g); c=rng.normal(size=4); k=ev>1e-9
    if not k.any(): continue
    c[k]*=np.sqrt(max(-(ev[~k]*c[~k]**2).sum(),0)/(ev[k]*c[k]**2).sum()); y=(U@c)@N; R=rng.uniform(.5,2)
    G1=np.outer(w,e); G2=rng.normal(size=(5,2))*np.array([1.5,1.5,.3,.3,.3])[:,None]; u=rng.normal(size=5)
    s=lambda u: sy(G2,np.outer(u,e)+np.outer(y,eh)+G1/R,f)
    c0=s(0*u); lin=np.array([s(v)-c0 for v in np.eye(5)]); u=u-(s(u))*lin/(lin@lin); H1=np.outer(u,e)+np.outer(y,eh); h=H1-G2/R
    if np.linalg.eigvalsh(T(h,h,f))[0]<=.1: continue
    X=np.array([[0,0,0],[0,0,R]]); M,err=Mat([G1,G2],h,X,f); z=rng.normal(size=(2,2)); Q=planeQ(f,rng); I=ns['integral']([G1,G2],h,R,f,Q,z)
    if not np.isfinite(I) or min(ns['lo'])<.02<max(ns['hi']) or min(ns['lo'])<=0: continue      # H_+ must stay invertible
    n2['lo'].clear(); I2=n2['integral']([G1,G2],h,R,f,Q,z); siz=2*np.pi*np.abs(M).max()*(z**2).sum()
    if min(n2['lo'])<=0 or abs(I2-I)>1e-3*siz: skipped+=1; continue                              # quadrature not converged: H_+ nearly singular
    I=I2
    lhs=2*np.pi*z.ravel()@M@z.ravel(); worst=max(worst,abs(I-lhs)/(2*np.pi*np.abs(M).max()*(z**2).sum())); done+=1
print("condition (N'): (y,y)=%.0e, w,y independent, Denef %.0e: worst relative error %.1e in 3 cases (%d skipped, not converged)"%(y@f@y,err,worst,skipped))
