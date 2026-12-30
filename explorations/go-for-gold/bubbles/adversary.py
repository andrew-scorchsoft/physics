"""Attack 'I4>0 everywhere => Mcal>=0' WITHOUT the omega condition (the only step Theorem 2 does not cover).
Hill climb: raise g = min over p of the smallest eigenvalue of S(p) relative to a positive reference form, keeping Mcal clearly indefinite.
g>0 with Mcal indefinite would be a counterexample.  Also: curl(omega) check for general charges, and the entropy bound (Corollary 5)."""
import numpy as np,sys,time
from core import *
from horizons import bps,sample,E8
def pin(M):
    U,s,Vt=np.linalg.svd(M); return M
def ev(Gs,h,X,p):
    M=Mcal(Gs,h,X); n=len(Gs); r=dist(X)
    d=np.array([max(abs(np.trace(M[2*a:2*a+2,2*a:2*a+2])),1e-12) for a in range(n)])**-.5; Mn=M*np.repeat(d,2)[:,None]*np.repeat(d,2)[None]
    H,ra=Hat(Gs,h,X,p); S=Sq(H); D=T(h,h)[None]+0
    for a in range(n):
        A=M[2*a:2*a+2,2*a:2*a+2]; w,v=np.linalg.eigh((A+A.T)/2); A=v@np.diag(abs(w))@v.T
        D=D+A[None]/ra[:,a,None,None]+T(Gs[a],Gs[a])[None]/ra[:,a,None,None]**2
    L=np.linalg.cholesky(D); Y=np.linalg.solve(L,S); Y=np.linalg.solve(L,np.swapaxes(Y,1,2)); return np.linalg.eigvalsh(Mn).min(),np.linalg.eigvalsh((Y+np.swapaxes(Y,1,2))/2).min()
def solve_h(Gs,h,X):
    n=len(Gs); r=dist(X); A=np.array([[symp(G,e) for e in E8] for G in Gs]); b=-np.array([sum(symp(Gs[a],Gs[c])/r[a,c] for c in range(n) if c!=a) for a in range(n)])
    return h+np.linalg.lstsq(A,b-A@h.ravel(),rcond=None)[0].reshape(2,2,2)
if __name__=="__main__":
    rng=np.random.default_rng(int(sys.argv[1])); n=int(sys.argv[2]); pbh=float(sys.argv[3]); Tm=float(sys.argv[4]); thr=float(sys.argv[5]) if len(sys.argv)>5 else -.05; t0=time.time(); best=[]; 
    # curl check
    s=None
    while s is None: s=sample(rng,3,.5)
    Gs,h,X=s; p=np.array([[.3,-.2,.5]])*np.abs(X).max(); e=1e-5*np.abs(X).max(); I=np.eye(3)
    dH=[(Hat(Gs,h,X,p+e*I[i])[0]-Hat(Gs,h,X,p-e*I[i])[0])[0]/(2*e) for i in range(3)]; H0=Hat(Gs,h,X,p)[0][0]; J=np.array([symp(H0,d)/2 for d in dH])
    dw=np.array([(omega(Gs,X,p+e*I[i])-omega(Gs,X,p-e*I[i]))[0]/(2*e) for i in range(3)]); c=np.array([dw[1,2]-dw[2,1],dw[2,0]-dw[0,2],dw[0,1]-dw[1,0]]); print("curl omega / (<H,dH>/2) =",c/J)
    k=0
    while time.time()-t0<Tm:
        s=sample(rng,n,pbh)
        if s is None: continue
        Gs,h,X=s; p=points(X,rng,400); m,g=ev(Gs,h,X,p)
        if m>thr: continue
        k+=1; st=.3
        for it in range(500):
            sc=st*10**rng.uniform(-2,0); G2=[]
            for G in Gs:
                g2=G+sc*np.abs(G).max()*rng.normal(size=(2,2,2))*.5
                if np.linalg.matrix_rank(T(G,G),tol=1e-9)<2:      # keep it a fluxed D6: rebuild from q,P
                    q=G[0,0,0]; P=np.array([-G[1,0,0],-G[0,1,0],-G[0,0,1]])/q+sc*rng.normal(size=3); g2=d6(q,P)
                elif not (np.linalg.eigvalsh(T(g2,g2)).min()>0 and np.linalg.eigvalsh(T(g2,g2,0)).min()>0): g2=G
                G2.append(g2)
            X2=X+sc*rng.normal(size=X.shape)*np.abs(X).max(); h2=solve_h(G2,h+sc*np.abs(h).max()*rng.normal(size=(2,2,2)),X2)
            if not all(np.linalg.eigvalsh(T(h2,h2,f)).min()>1e-3*np.trace(T(h2,h2,f)) for f in range(3)): continue
            p2=points(X2,rng,400)
            try: m2,g22=ev(G2,h2,X2,p2)
            except np.linalg.LinAlgError: continue
            if m2<=thr and g22>g: 
                m3,g3=ev(G2,h2,X2,points(X2,rng,1500)); g3=min(g3,g22)
                if g3>g: Gs,h,X,g,m=G2,h2,X2,g3,m2
            if g>0:
                m3,g=ev(Gs,h,X,points(X,rng,40000,-6,5)); 
                if g>0: print("SURVIVOR",m,g); np.save("surv_%d.npy"%k,np.array([*[x.ravel() for x in Gs],h.ravel()])); break
        best.append((g,m))
    best.sort(key=lambda t:-t[0]); print("n",n,"starts",k,"best g with eigmin<=%g:"%thr,[("%.3g"%a,"%.3g"%b) for a,b in best[:6]])
