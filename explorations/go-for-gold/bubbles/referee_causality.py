"""Hostile check of CAUSALITY.md. Own code; shares nothing with causality_check.py. About a minute.
Formulas typed from hep-th/0701216 (Bena-Warner) secs 5-6: Z_I, mu, k, omega_ij, metric; matrix from 1709.03985."""
import os; os.environ["OMP_NUM_THREADS"]="1"
import numpy as np, mpmath as mp, time
rng=np.random.default_rng(20261230)
# ---------- A. full 5D metric at 40 digits: is -g^{tt} (ZV) = I4-|w|^2, and is w the string-free solution? ----------
mp.mp.dps=40
def mpsol(n):
    while True:
        q=[int(x) for x in rng.integers(-3,4,n)]; q[-1]=1-sum(q[:-1])
        if 0 not in q: break
    X=[[mp.mpf(float(v)) for v in rng.normal(size=3)] for _ in range(n)]
    P=[[mp.mpf(float(v)) for v in rng.normal(size=n)] for _ in range(3)]
    l=[mp.mpf(float(v)) for v in np.exp(rng.normal(size=2)*.5)]; l.append(1/(l[0]*l[1]))
    r=lambda a,b: mp.sqrt(sum((X[a][i]-X[b][i])**2 for i in range(3)))
    # paper's M2 X = B with centre 0 removed (sign conventions as printed)
    al=lambda a,b: 0 if a==b else q[a]*q[b]/r(a,b)*((P[0][b]-P[0][a])*(P[1][b]-P[1][a])-l[2]*r(a,b))
    M=mp.matrix(n-1,n-1); B=mp.matrix(n-1,1)
    for a in range(1,n):
        for b in range(1,n): M[a-1,b-1]=al(a,b)-(sum(al(a,c) for c in range(n)) if a==b else 0)
        B[a-1]=sum(q[a]*q[b]*(l[0]*(P[0][b]-P[0][a])+l[1]*(P[1][b]-P[1][a])) for b in range(n))
    s=mp.lu_solve(M,B); P[2]=[P[2][0]]+[P[2][0]+s[a] for a in range(n-1)]
    return q,X,P,l,M,r
def fields(sol,p):
    q,X,P,l,M,r=sol; n=len(q); ra=[mp.sqrt(sum((p[i]-X[a][i])**2 for i in range(3))) for a in range(n)]
    k=[[q[a]*P[I][a] for a in range(n)] for I in range(3)]
    V=sum(q[a]/ra[a] for a in range(n)); K=[sum(k[I][a]/ra[a] for a in range(n)) for I in range(3)]
    L=[l[I]-sum(k[(I+1)%3][a]*k[(I+2)%3][a]/q[a]/ra[a] for a in range(n)) for I in range(3)]
    Mh=-sum(l[I]*k[I][a] for I in range(3) for a in range(n))/2+sum(k[0][a]*k[1][a]*k[2][a]/(2*mp.mpf(q[a])**2)/ra[a] for a in range(n))
    return V,K,L,Mh
def omega(sol,p):                                  # B-W omega_ij (their z axis along the pair), coefficient (1/2) q q Pi Pi Pi per pair
    q,X,P,l,M,r=sol; w=[mp.mpf(0)]*3
    for i in range(len(q)):
        for j in range(i+1,len(q)):
            d=r(i,j); e=[(X[i][c]-X[j][c])/d for c in range(3)]; u=[p[c]-X[j][c] for c in range(3)]      # j at z=0=b, i at z=d=a
            z=sum(e[c]*u[c] for c in range(3)); rho2=sum(x*x for x in u)-z*z; ri=mp.sqrt(rho2+(z-d)**2); rj=mp.sqrt(rho2+z*z)
            f=-(rho2+(z-d+ri)*(z-rj))/(d*ri*rj)/rho2          # dphi = (e x u)/rho^2
            c0=[e[1]*u[2]-e[2]*u[1],e[2]*u[0]-e[0]*u[2],e[0]*u[1]-e[1]*u[0]]
            G=q[i]*q[j]*(P[0][j]-P[0][i])*(P[1][j]-P[1][i])*(P[2][j]-P[2][i])/2
            for c in range(3): w[c]+=G*f*c0[c]
    return w
def ourw(sol,p):                                   # formula in CAUSALITY.md
    q,X,P,l,M,r=sol; w=[mp.mpf(0)]*3
    for i in range(len(q)):
        for j in range(i+1,len(q)):
            u=[p[c]-X[i][c] for c in range(3)]; v=[p[c]-X[j][c] for c in range(3)]; ri=mp.norm(u); rj=mp.norm(v)
            c0=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]]
            G=q[i]*q[j]*(P[0][j]-P[0][i])*(P[1][j]-P[1][i])*(P[2][j]-P[2][i])/(r(i,j)*ri*rj*(ri+rj+r(i,j)))
            for c in range(3): w[c]+=G*c0[c]
    return w
e1=e2=e3=mp.mpf(0)
for t in range(40):
    s=mpsol(int(rng.integers(2,6))); p=[mp.mpf(float(v)) for v in rng.normal(size=3)]
    V,K,L,Mh=fields(s,p); h=mp.mpf(10)**-12; w=omega(s,p); w2=ourw(s,p)
    e1=max(e1,min(max(abs(a-g*b) for a,b in zip(w,w2)) for g in (1,-1))/mp.norm(w))
    dv=[];dw=[]
    for c in range(3):
        a=list(p);b=list(p);a[c]+=h;b[c]-=h; Fa,Fb=fields(s,a),fields(s,b)
        g=lambda x,y:(x-y)/(2*h); dv.append((g(Fa[0],Fb[0]),[g(Fa[1][I],Fb[1][I]) for I in range(3)],[g(Fa[2][I],Fb[2][I]) for I in range(3)],g(Fa[3],Fb[3])))
        dw.append([g(x,y) for x,y in zip(omega(s,a),omega(s,b))])
    curl=[dw[1][2]-dw[2][1],dw[2][0]-dw[0][2],dw[0][1]-dw[1][0]]
    rhs=[V*D[3]-Mh*D[0]+sum(K[I]*D[2][I]-L[I]*D[1][I] for I in range(3))/2 for D in dv]
    e2=max(e2,max(abs(a-b) for a,b in zip(curl,rhs))/mp.norm(rhs))
    Z=[K[(I+1)%3]*K[(I+2)%3]/V+L[I] for I in range(3)]; Z3=Z[0]*Z[1]*Z[2]
    mu=K[0]*K[1]*K[2]/V**2+sum(K[I]*L[I] for I in range(3))/(2*V)+Mh; I4=Z3*V-mu**2*V**2
    ZZ=mp.sign(Z3)*abs(Z3)**(mp.mpf(1)/3)
    A=[mp.mpf(float(v)) for v in rng.normal(size=3)]                      # any value: g^tt can't depend on it
    one=mp.matrix([0,1]+A); k=mp.matrix([1,mu]+[mu*A[c]+w[c] for c in range(3)])
    g=-k*k.T/ZZ**2+ZZ/V*one*one.T
    for c in range(3): g[2+c,2+c]+=ZZ*V
    e3=max(e3,abs(-(g**-1)[0,0]*ZZ*V/(I4-sum(x*x for x in w))-1))
print(f"A 40 solutions, 40 digits: formula vs B-W omega_ij {mp.nstr(e1,3)}; curl equation {mp.nstr(e2,3)}; -g^tt ZV/(I4-w^2)-1 {mp.nstr(e3,3)}")
# ---------- B. kernel constant ----------
def Kern(X,c,n=None):
    R=np.linalg.norm(X,axis=1); D=np.linalg.norm(X[:,None]-X[None],axis=2); C=np.cross(X[:,None],X[None])/(R[:,None]+R[None]+D)[...,None]; sc=np.sqrt(R[:,None]*R[None])
    A=(R[:,None]+R[None]-D)/2/sc; C=C/sc[...,None]
    if n is not None: return A+1j*c*C@n
    x,y,z=C[...,0],C[...,1],C[...,2]; return np.block([[A+1j*c*z,1j*c*(x-1j*y)],[1j*c*(x+1j*y),A-1j*c*z]])
gx,gw=np.polynomial.legendre.leggauss(300); s=(gx+1)/2; th=np.pi*s**2; u=60*s**4; wt=np.pi*s*np.sin(th)*gw; wu=120*s**3*gw
G=1/(2*np.cosh(u[:,None]/2)+np.sqrt(4*np.sinh(u[:,None]/2)**2+4*np.sin(th/2)**2))
g=lambda l,k: 4*np.pi*np.einsum('i,ij,j',wu*np.cos(k*u),G,wt*np.polynomial.legendre.legval(np.cos(th),np.eye(l+1)[l]))
er=0
for l in range(1,7):
    for k in (0,.7,2,5):
        a,b,d=g(l-1,k),g(l,k),g(l+1,k); er=max(er,abs(((2*l+1)*b+l*a+(l+1)*d)/(l*(a-d))/(((l+.5)**2+k*k)/(2*l))-1))
print(f"B channel (l,k) allows constant c up to ((l+1/2)^2+k^2)/(2l): max rel. error {er:.1e}; minimum 9/8 at l=1,k=0")
mp.mp.dps=40; el=mp.mpf(0)
def Fr(a,b): d=mp.norm([x-y for x,y in zip(a,b)]); A,Bn=mp.norm(a),mp.norm(b); return (d-(A+Bn)*mp.log(A+Bn+d))/A
for _ in range(50):
    a,b=[[mp.mpf(float(v)) for v in rng.normal(size=3)] for _ in range(2)]; h=mp.mpf(10)**-8; tot=-6*Fr(a,b)
    for c in range(3):
        for s_ in (h,-h): e=list(a); e[c]+=s_; tot+=Fr(e,b)
    el=max(el,abs(mp.norm(a)**3*tot/h**2-mp.norm(b)+mp.norm([x-y for x,y in zip(a,b)])))
print("  |a|^3 Lap(F/|a|) = |b|-|a-b|, F=|a-b|-(|a|+|b|)log P: error",mp.nstr(el,3))
m=48; ph=2*np.pi*np.arange(m)/m; rad=np.exp(np.linspace(-12,12,17)); Y=np.array([[r*np.cos(a),r*np.sin(a),0] for r in rad for a in ph[::4]])
f=rng.normal(size=(60,3)); f/=np.linalg.norm(f,axis=1)[:,None]; Y3=np.concatenate([r*f[:30] for r in np.exp(np.linspace(-12,12,17))])
print("  smallest eigenvalue, 3D matrix kernel, c=1,1.12,1.2:",[f"{np.linalg.eigvalsh(Kern(Y3,c))[0]:.1e}" for c in (1,1.12,1.2)],
      "| one-n kernel, planar points, c=1,1.12,1.2:",[f"{np.linalg.eigvalsh(Kern(Y,c,np.array([0,0,1.])))[0]:.1e}" for c in (1,1.12,1.2)])
# ---------- C. adversarial search ----------
def build(q,X,P0,P1,l):
    n=len(q); r=np.linalg.norm(X[:,None]-X[None],axis=2)+np.eye(n); D0=P0[None]-P0[:,None]; D1=P1[None]-P1[:,None]
    a=q[:,None]*q[None]*(D0*D1/r-l[2]); np.fill_diagonal(a,0); M=(a-np.diag(a.sum(1)))[1:,1:]
    ev=np.linalg.eigvalsh(M)
    if ev[0]<=1e-9*ev[-1]: return None
    B=(q[:,None]*q[None]*(l[0]*D0+l[1]*D1)).sum(1)[1:]; P2=np.concatenate([[0],np.linalg.solve(M,B)])
    N=np.zeros((n,n)); N[1:,1:]=M; N[0,1:]=N[1:,0]=-M.sum(0); N[0,0]=M.sum(); return N+l[2]*np.outer(q,q),P2,r,D0*D1
def ratio(q,X,P0,P1,l,b,p):
    """(|w|^2/I4, S0) at points p (m,3), from the positive form of S; stable in throats."""
    N,P2,r,DD=b; u=X[None]-p[:,None]; ra=np.linalg.norm(u,axis=2); den=ra[:,:,None]+ra[:,None]+r
    G=(ra[:,:,None]+ra[:,None]-r*(1-np.eye(len(q))))/2/(ra[:,:,None]*ra[:,None]); NG=N*G
    S0=NG.sum((1,2)); c=(NG*P2).sum((1,2))/S0; t=P2[None]-c[:,None]; m=np.einsum('mij,mi,mj->m',NG,t,t)+l[0]*l[1]; I4=S0*m
    g=q[:,None]*q[None]*DD*(P2[None]-P2[:,None])/r/den/(ra[:,:,None]*ra[:,None])
    w=.5*np.einsum('mij,mijc->mc',g,np.cross(u[:,:,None],u[:,None])); return (w**2).sum(1)/I4,S0,I4
viol=0;count=0;other=0;kinds=np.zeros(5);elite={};floor=9.
def points(X,m):
    n=len(X); i,j=rng.integers(n,size=(2,m)); d=np.linalg.norm(X[i]-X[(i+1+rng.integers(n-1,size=m))%n],axis=1)
    return X[i]+(X[j]-X[i])*rng.uniform(-.2,1.2,(m,1))+rng.normal(size=(m,3))*(d*10**rng.uniform(-3,1,m))[:,None]
def test(q,X,P0,P1,l,b,p):
    """counts violations of the sharper floor; also tracks min -g^tt = (I4-w^2)/(ZV) for l0l1l2=1."""
    global viol,floor
    R,S0,I4=ratio(q,X,P0,P1,l,b,p); viol+=(I4*(1-81/64*R)<l[0]*l[1]*S0*(1-1e-7)).sum()
    P2=b[1]; ra=np.linalg.norm(X[None]-p[:,None],axis=2); r=b[2]; T=(q[:,None]*q[None])/(ra[:,:,None]*ra[:,None]); ZV=1
    for i,(A,B) in enumerate(((P1,P2),(P0,P2),(P0,P1))): ZV=ZV*(l[i]*(q/ra).sum(1)-(T*(A-A[:,None])*(B-B[:,None])).sum((1,2))/2)
    floor=min(floor,(I4*(1-R)/np.cbrt(ZV))[(ra.min(1)>1e-3*r.min())&(np.abs(P2).max()<1e3)].min(initial=9)); return R
t0=time.time()
while time.time()-t0<22:
    n=int(rng.integers(2,9)); kind=int(rng.integers(5)); q=rng.integers(-4,5,n).astype(float); q[-1]=1-q[:-1].sum()
    if (q==0).any(): continue
    X=rng.normal(size=(n,3))
    if kind==1: X*=[1,1e-3,1e-3]                              # near-collinear
    if kind==2 and n>2: X[1]=X[0]+1e-4*rng.normal(size=3)     # near-coincident
    if kind==3: X*=(10**rng.uniform(-3,1,n))[:,None]          # hierarchical
    l=np.exp(rng.normal(size=3)*.5); l/=np.prod(l)**(1/3)
    P0=rng.normal(size=n)+np.sign(q)*rng.uniform(0,4); P1=P0*rng.uniform(0,1)+rng.uniform(0,1)*rng.normal(size=n)+np.sign(q)*rng.uniform(0,4)
    lam=10**rng.uniform(-3,1); b=build(q,X*lam,P0,P1,l)
    if b is None: continue
    if kind==4:                                               # grow until just inside the wall det M2=0: P2 large, deep throat
        hi=lam
        while build(q,X*hi,P0,P1,l) is not None and hi<1e6: hi*=2
        lo=lam
        for _ in range(int(rng.integers(5,28))):
            md=(lo+hi)/2
            if build(q,X*md,P0,P1,l) is None: hi=md
            else: lo=md
        lam=lo; b=build(q,X*lam,P0,P1,l)
    X=X*lam; p=points(X,60)
    tr=test(q,X,P0,P1,l,b,p); count+=1; kinds[kind]+=1; P2=b[1]
    for A,B,lc in ((P1,P2,l[[1,2,0]]),(P0,P2,l[[0,2,1]])): other+=build(q,X,A,B,lc) is None
    e=elite.setdefault(n,[]); e.append((tr.max(),q,X,P0,P1,l,p[tr.argmax()][None])); e.sort(key=lambda z:-z[0]); del e[8:]
best={}; keep=(0,)
for n,e in sorted(elite.items()):                             # climb from the eight best of each n
    for st in e:
        cur=list(st); sg=.3; t1=time.time(); q,l=st[1],st[5]
        while time.time()-t1<.5:                              # move positions, fluxes and p together
            f=lambda k: sg*rng.normal(size=k)*(rng.random(k)<.5)
            sX=cur[2]+f((n,3))*np.linalg.norm(cur[2]-cur[6],axis=1)[:,None]; a=cur[3]*(1+f(n)); d=cur[4]*(1+f(n)); bb=build(q,sX,a,d,l)
            if bb is not None:
                pp=np.concatenate([cur[6],cur[6]+sg*rng.normal(size=(7,3))*np.linalg.norm(sX-cur[6],axis=1).min()]); RR=test(q,sX,a,d,l,bb,pp)
                if RR.max()>cur[0]: cur=[RR.max(),q,sX,a,d,l,pp[RR.argmax()][None]]; sg=min(sg*1.5,.5); continue
            sg=sg*.98 if sg>1e-5 else .3
        if cur[0]>best.get(n,0): best[n]=cur[0]
        if cur[0]>keep[0]: keep=cur
print("C solutions with M2>0:",count,"by kind (generic, collinear, coincident, hierarchical, near-wall):",kinds.astype(int))
print("  violations of I4-(81/64)|w|^2 >= l0 l1 Z2V:",viol,"| M0 or M1 not positive:",other)
print("  lowest -g^{tt} seen (l0l1l2=1; expected floor 1):",floor)
print("  best |w|^2/I4 by n:",{k:round(float(v),4) for k,v in sorted(best.items())})
# worst point found in a longer run (three seeds, 7 minutes each)
q=np.array([1.,1,-1]); X=np.array([[-.00070477,-.00148706,.00361264],[.00038757,-.00168963,-.00056876],[-.00201428,.00164116,.00015914]])
P0=np.array([2.63947209,5.12924487,-2.90357837]); P1=np.array([.37310461,2.0119846,-.63679437]); l=np.array([.58874792,1.64446062,0]); l[2]=1/(l[0]*l[1]); p=np.array([[-.00076904,-.00047557,.0011044600]])
b=build(q,X,P0,P1,l); R=ratio(q,X,P0,P1,l,b,p)[0][0]; keep=max(keep,(R,q,X,P0,P1,l,p),key=lambda z:z[0])
# confirm the best point from the original harmonic functions, 40 digits
_,q,X,P0,P1,l,p=keep; _,P2,_,_=build(q,X,P0,P1,l); F=lambda a:[mp.mpf(float(v)) for v in a]
r=lambda a,b: mp.norm([mp.mpf(float(X[a][i]))-mp.mpf(float(X[b][i])) for i in range(3)])
P2=F(P2); sol=([int(x) for x in q],[F(x) for x in X],[F(P0),F(P1),P2],F(l),None,r); V,K,L,Mh=fields(sol,F(p[0])); w=omega(sol,F(p[0]))
J=-(Mh*V)**2-2*Mh*K[0]*K[1]*K[2]-Mh*V*sum(K[i]*L[i] for i in range(3))-sum(K[i]*L[i] for i in range(3))**2/4+V*L[0]*L[1]*L[2]+sum(L[i]*L[j]*K[i]*K[j] for i,j in ((0,1),(0,2),(1,2)))
print("  best point from B-W's own quartic invariant:",mp.nstr(sum(x*x for x in w)/J,6),"q=",q)
