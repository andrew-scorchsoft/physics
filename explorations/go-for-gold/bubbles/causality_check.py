"""Checks the pieces of bubbles/CAUSALITY.md with its own code (numpy only, not the scout's).
1. kernel identity  K_ab 1 + i sigma.C_ab = (|a||b| + (sigma.a)(sigma.b)) / (|a|+|b|+|a-b|)
2. curl omega = -<H,grad H>/2 by finite differences fixes the sign and size of omega
3. the exact identity  S0|x|^2 + 2 S1 Re x + S2 -/+ 2 Im(x) n.omega = N[y,y*] + S_h(x)
4. I4 - |omega|^2 >= floor on random solutions with M2 > 0"""
import numpy as np
rng=np.random.default_rng(7)
s=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
def nrm(v): return np.linalg.norm(v,axis=-1)
# 1
e=0
for _ in range(2000):
    a,b=rng.normal(size=(2,3)); P=nrm(a)+nrm(b)+nrm(a-b); sa,sb=[np.tensordot(v,s,1) for v in (a,b)]
    e=max(e,abs((nrm(a)+nrm(b)-nrm(a-b))/2*np.eye(2)+1j*np.tensordot(np.cross(a,b),s,1)/P-(nrm(a)*nrm(b)*np.eye(2)+sa@sb)/P).max())
print("1 kernel identity error",e)
def sol(n):                                       # flat-space asymptotics, unit moduli l_I=1
    while True:
        q=rng.integers(-4,5,n).astype(float); q[-1]=1-q[:-1].sum()
        if (q==0).any(): continue
        X=rng.normal(size=(n,3))*10**rng.uniform(-1,.7); P=rng.normal(size=(3,n)); P[1]=P[0]+rng.uniform(.05,1)*rng.normal(size=n)
        r=nrm(X[:,None]-X[None])+np.eye(n); D=[p[None]-p[:,None] for p in P]
        W=-(q[:,None]*q[None])*D[0]*D[1]/r                       # weights of N
        # bubble: sum_b qaqb D0 D1 D2/r = qa h(P_a), h=c-x0-x1-x2, c=sum q(P0+P1+P2). Linear in P2.
        A=-W-np.diag((-W).sum(1))                                # sum_b (-W)(P2b-P2a)
        B=q[:,None]*q[None]-np.diag(q)                           # qa(sum q_b P2_b - P2_a)
        rhs=q*((q@(P[0]+P[1]))-P[0]-P[1])
        P[2]=np.linalg.lstsq(A-B,rhs,rcond=None)[0]
        D2=P[2][None]-P[2][:,None]; c=(q*P.sum(0)).sum()
        res=(-W*D2).sum(1)-q*(c-P.sum(0))
        if abs(res).max()>1e-8: continue
        return q,X,P,r,W,c
def harm(q,X,P,c,p):                              # H coefficient tensor (x0,x1,x2 powers)
    ra=nrm(p-X); H=np.zeros((2,2,2)); H[0,0,0]=c; H[1,0,0]=H[0,1,0]=H[0,0,1]=-1
    for a in range(len(q)): H=H+q[a]/ra[a]*np.einsum('a,b,c',[-P[0][a],1],[-P[1][a],1],[-P[2][a],1])
    return H
def S(H):                                         # BC-AD as a quadratic in x2: returns S0,S1,S2
    A,B,C,D=H[1,1],H[1,0],H[0,1],H[0,0]           # each (const, x2 coeff)
    f=lambda u,v:np.array([u[1]*v[1],(u[0]*v[1]+u[1]*v[0])/2,u[0]*v[0]]); return f(B,C)-f(A,D)
def symp(G,H):
    t=0
    for i in np.ndindex(2,2,2):
        j=tuple(1-k for k in i); t+=(-1)**sum(i)*G[i]*H[j]
    return t                                      # normalised so <G_a,G_b> = q_a q_b D0 D1 D2
def om(q,X,P,r,p):
    u=X-p; ra=nrm(u); w=np.zeros(3)
    for a in range(len(q)):
        for b in range(a+1,len(q)):
            G=q[a]*q[b]*np.prod(P[:,b]-P[:,a]); w+=G*np.cross(u[a],u[b])/(r[a,b]*ra[a]*ra[b]*(ra[a]+ra[b]+r[a,b]))
    return w
worst=0;wc=0
for t in range(300):
    n=rng.integers(2,7); q,X,P,r,W,c=sol(n)
    ga=[q[a]*np.einsum('a,b,c',[-P[0][a],1],[-P[1][a],1],[-P[2][a],1]) for a in range(2)]
    assert np.isclose(symp(*ga),q[0]*q[1]*np.prod(P[:,1]-P[:,0]))
    p=X[0]+rng.normal(size=3)*nrm(X[0]-X[1]); H=harm(q,X,P,c,p); S0,S1,S2=S(H)
    # 2 curl
    h=1e-4*nrm(p-X).min(); I=np.eye(3)
    d=np.array([(om(q,X,P,r,p+h*i)-om(q,X,P,r,p-h*i))/(2*h) for i in I]); curl=np.array([d[1,2]-d[2,1],d[2,0]-d[0,2],d[0,1]-d[1,0]])
    g=np.array([symp(H,(harm(q,X,P,c,p+h*i)-harm(q,X,P,c,p-h*i))/(2*h)) for i in I])
    wc=max(wc,min(nrm(curl-k*g)/nrm(g) for k in (.5,-.5)))
    if t<3: print("  curl/<H,dH>",curl/g)
    # 3 exact identity with a unit vector nn and complex x
    nn=rng.normal(size=3);nn/=nrm(nn);x=complex(*rng.normal(size=2))*3
    Xi=(X-p)/(nrm(X-p)**2)[:,None]; R=nrm(Xi); DD=nrm(Xi[:,None]-Xi[None])
    K=(R[:,None]+R[None]-DD)/2+1j*np.cross(Xi[:,None],Xi[None])@nn/(R[:,None]+R[None]+DD)   # <z_a|z_b>
    y=x-P[2]; T=np.conj(y)[:,None]*y[None]*K                                          # <y_a|y_b>
    N=.5*(W*(np.real(np.diag(T))[:,None]+np.real(np.diag(T))[None]-2*np.real(T))).sum()
    # mu_a=-q_a d2h=q_a ; S_h = l0 l1 = 1
    rhs=N+(q*np.real(np.diag(T))).sum()+1
    lhs=[S0*abs(x)**2+2*S1*x.real+S2+k*2*x.imag*(nn@om(q,X,P,r,p)) for k in (1,-1)]
    sc=abs(S0)*abs(x)**2+abs(S1*x)+abs(S2)+1
    worst=max(worst,min(abs(l-rhs) for l in lhs)/sc)
print("2 curl omega = +-<H,grad H>/2, worst relative error",wc); print("3 complex identity, worst relative error",worst)
cnt=0;mx=0;bad=0
import time;t0=time.time()
while time.time()-t0<25:
    n=rng.integers(2,6); q,X,P,r,W,c=sol(n)
    M=np.diag(W.sum(1)-np.diag(W))-(W-np.diag(np.diag(W)))+np.diag(q)-np.outer(q,q)    # N minus l2 (sum q y)^2
    if np.sort(np.linalg.eigvalsh(M))[1]<=1e-9 or np.linalg.eigvalsh(M)[0]<-1e-9: continue
    cnt+=1
    for _ in range(40):
        p=X[rng.integers(n)]+rng.normal(size=3)*nrm(X[0]-X[1])*10**rng.uniform(-2,1.5); s_=S(harm(q,X,P,c,p)); I4=s_[0]*s_[2]-s_[1]**2; w=om(q,X,P,r,p)
        mx=max(mx,w@w/I4); bad+=(I4-w@w<s_[0]*(1-1e-7))
print("4 solutions",cnt,"max |omega|^2/I4",mx,"points below the floor I4-|omega|^2 >= S0 S_h:",bad)
