"""K4. Expanding patch of de Sitter space (H = 1), link rule, one smooth blob at conformal time -1. No ordinary vacuum put in by hand.
Starting state: W = a + i Delta/2 + L L^T/4a, L = links to the past (../de-sitter/PROOF.md, Theorem 3a). Mended: W' = G^1/2 J_+ G^1/2,
G = W + W^T, J = G^-1/2 iDelta G^-1/2 (../referee-3). Region: past light cone of a point just after the blob, cut at conformal time -e0.
The blob is weighted so that Bunch-Davies gives exactly 1/(16 pi^2 s^2), s = conformal width = proper width.
Compared with the same recipe in smooth space (averaged rule, no points; blob on the axis, so only (time, radius) matter).
Usage: patch4.py links.so rho s e0 top webs seed a1 a2 ...      a in units of rho^(3/4)"""
from web4 import *
from scipy.linalg import eigh,cholesky,solve_triangular
rho,s,e0,top=map(float,sys.argv[2:6]); webs,seed=int(sys.argv[6]),int(sys.argv[7]); As=[float(x)*rho**.75 for x in sys.argv[8:]]; k=KA*rho**.5; vac=1/(16*pi**2*s*s)
# interval volume V(q), q = Z-1 = 2 tan^2 a : V = 8 pi int_0^a dt cos^-4 t int_0^(a-t) sin^2
al=np.linspace(0,1.45,1500)
def Vol(a): t=np.linspace(0,a,801); y=(( a-t)/2-np.sin(2*(a-t))/4)/np.cos(t)**4; return 8*pi*np.sum((y[1:]+y[:-1])/2)*(t[1]-t[0]) if a>0 else 0.
V=np.array([Vol(a) for a in al]); qg=2*np.tan(al)**2; qf=np.linspace(0,1,20001)**2*qg[-1]; Vf=np.interp(qf,qg,V); e=np.exp(-rho*Vf); If=np.concatenate([[0],np.cumsum((e[1:]+e[:-1])/2*np.diff(qf))])
def half(X,f,G):                                        # f.W'.f by full solve
    c=cholesky(G,lower=True); J=solve_triangular(c,solve_triangular(c,X,lower=True).T,lower=True).T; w,U=eigh(J.T@J); y=U.T@(c.T@f); return (y*y)@np.sqrt(np.maximum(w,0))/2
def cont(h,a):
    t=np.arange(-e0+h/2,-top,h); r=np.arange(h/2,e0,h); t,r=[z.ravel() for z in np.meshgrid(t,r,indexing='ij')]; ok=r<-top-t; t,r=t[ok],r[ok]; mu=rho*4*pi*r*r*h*h/t**4
    dt=t[None]-t[:,None]; ee=t[None]*t[:,None]; rr=np.outer(r,r); q=lambda R:np.interp(np.maximum(dt**2-R**2,0)/(2*ee),qf,If)
    A=np.sign(dt)*k*2*ee*(q(r[:,None]-r)-q(r[:,None]+r))/(4*rr)*np.sqrt(np.outer(mu,mu)); f=abs(t)**3/rho*np.exp(-((t+1)**2+r*r)/(2*s*s))/(2*pi*s*s)**2*np.sqrt(mu)
    L=np.where(dt<0,A,0); return half(A,f,2*a*np.eye(len(t))+L@L.T/(2*a))/vac,(a*(f@f)+((L.T@f)**2).sum()/(4*a))/vac,half(A,f,np.eye(len(t)))/vac,(f@f)
def cg(A,b,x0=None):
    x=np.zeros_like(b); r=b.copy(); p=r.copy(); rr=r@r; r0=rr
    for _ in range(3000):
        y=A(p); c=rr/(p@y); x+=c*p; r-=c*y; n=r@r
        if n<1e-18*r0: break
        p=r+n/rr*p; rr=n
    return x
def lanc(D,f,G,Gi,K=70):                                # f.W'.f, Lanczos in <a,b> = a.G^-1.b
    Q=np.zeros((K,len(f))); B=np.zeros_like(Q); u=G(f); n0=np.sqrt(u@f); Q[0]=u/n0; B[0]=f/n0; al_=[];be=[]
    for j in range(K):
        y=D@B[j]; w=-(D@Gi(y)); al_.append(w@B[j])
        for _ in (0,1): w-=Q[:j+1].T@(B[:j+1]@w)
        if j+1==K: break
        g=Gi(w); b=np.sqrt(w@g); be.append(b); Q[j+1]=w/b; B[j+1]=g/b
    l,U=np.linalg.eigh(np.diag(al_)+np.diag(be,1)+np.diag(be,-1)); return n0**2*(U[0]**2@np.sqrt(np.maximum(l,0)))/2
rng=np.random.default_rng(seed); g=np.linspace(-e0,-top,20001); d=4*pi/3*(-top-g)**3/g**4; cu=np.concatenate([[0],np.cumsum((d[1:]+d[:-1])/2*np.diff(g))]); res=[]
for w_ in range(webs):
    N=rng.poisson(rho*cu[-1]); t=np.sort(np.interp(rng.random(N)*cu[-1],cu,g)); n=rng.normal(size=(N,3)); n/=np.linalg.norm(n,axis=1)[:,None]; x=n*((-top-t)*rng.random(N)**(1/3))[:,None]; p=np.c_[t,x]
    D=None; L_=ctypes.CDLL(sys.argv[1]); L_.links.restype=ctypes.c_long; cap=int(N*(150+3*N**.5)); I=np.empty(cap,np.int32); J=np.empty(cap,np.int32); P=ctypes.c_void_p; qq=p.astype(np.float32).copy('C')
    m=L_.links(N,4,qq.ctypes.data_as(P),ctypes.c_float(1e9),I.ctypes.data_as(P),J.ctypes.data_as(P),ctypes.c_long(cap)); assert m>0,m
    R=sp.csr_matrix((np.full(m,k),(I[:m],J[:m])),shape=(N,N)); D=R-R.T; Lp=-R.T.tocsr(); Lt=Lp.T.tocsr()   # Lp[x,y], y earlier
    f=abs(t)**3/rho*np.exp(-((p-[-1,0,0,0])**2).sum(1)/(2*s*s))/(2*pi*s*s)**2; near=np.argsort(((p-[-1,0,0,0])**2).sum(1))[:3]; row=[]
    for a in As:
        G=lambda u:2*a*u+Lp@(Lt@u)/(2*a); Gi=lambda u:cg(G,u); E=np.eye(1,N,near[0])[0]
        row+=[lanc(D,f,G,Gi)/vac,(f@G(f))/2/vac,lanc(D,E,G,Gi)/rho**.5]
    idn=lambda u:u; row+=[lanc(D,f,idn,idn)/vac]; res.append(row)
r=np.array(res); m=r.mean(0); se=r.std(0,ddof=1)/webs**.5 if webs>1 else 0*m
print(f"rho={rho} s={s} s/l={s*rho**.25:.2f} e0={e0} top={top} N~{rho*cu[-1]:.0f} webs={webs} past links near blob {Lt[:,near].getnnz()/3:.1f}",flush=True)
for i,a in enumerate(As):
    c=[cont(h,a) for h in ((.09,.07) if e0<5 else (.13,.11))]; print(f"  a={a/rho**.75:.3g} rho^3/4 (b=rho/2a={rho/2/a:.1f}): variance/Bunch-Davies: mended {m[3*i]:.3f}+-{se[3*i]:.3f} (smooth space {c[0][0]:.3f} {c[1][0]:.3f}) | starting state {m[3*i+1]:.3f}+-{se[3*i+1]:.3f} (smooth {c[1][1]:.3f}) | mended W(x,x) l^2 {m[3*i+2]:.3f}",flush=True)
print(f"  SJ of the region {m[-1]:.3f}+-{se[-1]:.3f} (smooth {c[1][2]:.3f})",flush=True)
