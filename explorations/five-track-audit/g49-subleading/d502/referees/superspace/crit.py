"""Bosonic critical points of S = S_v + S_h + zeta^{ab} Tr D_ab for U(k) (fund + adj hyper), complexified."""
import sympy as sp, numpy as np, itertools, pickle, os
from eng import sgn,E4,ep
def build(k,adj=True,chi=True):
    V=[]; 
    def mat(n,r,c):
        m=sp.Matrix(r,c,lambda i,j: sp.Symbol(f"{n}_{i}{j}")); V.extend(list(m)); return m
    N=k+(k*k if adj else 0); f={}
    for a in(0,1): f['w',a]=mat(f'w{a}',N,1)
    for a in(0,1): f['wb',a]=mat(f'b{a}',1,N)
    for A in range(4):
        for C in range(A+1,4): f['X',A,C]=mat(f'X{A}{C}',k,k) if chi else sp.zeros(k,k)
    for a,c in((0,0),(0,1),(1,1)): f['D',a,c]=mat(f'D{a}{c}',k,k)
    z={(a,c):sp.Symbol(f'z{a}{c}') for a,c in((0,0),(0,1),(1,1))}
    I=sp.eye(k)
    def rep(M):
        if not adj: return M
        return sp.diag(M,sp.kronecker_product(M,I)-sp.kronecker_product(I,M.T))
    D=lambda a,b:f['D',min(a,b),max(a,b)]; Z=lambda a,b:z[min(a,b),max(a,b)]
    S=0
    for a in(0,1):
        for c in(0,1):
            b=1-a;d=1-c;e_=ep[a][b]*ep[c][d]
            S+=e_*((D(a,c)*D(b,d)).trace()-(f['wb',a]*rep(D(b,d))*f['w',c])[0]+2*Z(a,c)*D(b,d).trace())
    if chi:
        dual={};pr=[(A,C) for A in range(4) for C in range(A+1,4)]
        for (A,C,E,Q),s in E4:
            if A<C and E<Q: dual[A,C]=((E,Q),s)
        XX=sp.zeros(k,k)
        for p in pr:
            q,s=dual[p]; XX+=s*rep(f[('X',)+p])*rep(f[('X',)+q]) if False else sp.zeros(k,k)
        W=sp.zeros(N,N)
        for p in pr:
            q,s=dual[p]; W+=s*rep(f[('X',)+p])*rep(f[('X',)+q])
        for a in(0,1): S+=sp.Rational(1,8)*4*ep[a][1-a]*(f['wb',a]*W*f['w',1-a])[0]
        for p in pr:
            for q in pr:
                p2,s1=dual[p];q2,s2=dual[q]
                c1=f[('X',)+p]*f[('X',)+q]-f[('X',)+q]*f[('X',)+p];c2=f[('X',)+p2]*f[('X',)+q2]-f[('X',)+q2]*f[('X',)+p2]
                S+=-sp.Rational(16*s1*s2,64)*(c1*c2).trace()
    S=sp.expand(S); zs=[z[0,0],z[0,1],z[1,1]]
    g=[sp.diff(S,v) for v in V]; H=[[sp.diff(x,v) for v in V] for x in g]
    G=sp.lambdify([V,zs],g,'numpy',cse=True); J=sp.lambdify([V,zs],H,'numpy',cse=True); SS=sp.lambdify([V,zs],S,'numpy')
    return V,G,J,SS
def unpack(x,k,adj=True,chi=True):
    N=k+(k*k if adj else 0); f={};i=0
    def t(r,c):
        nonlocal i
        m=np.array(x[i:i+r*c]).reshape(r,c); i+=r*c; return m
    for a in(0,1): f['w',a]=t(N,1)
    for a in(0,1): f['wb',a]=t(1,N)
    for A in range(4):
        for C in range(A+1,4): f['X',A,C]=t(k,k) if chi else np.zeros((k,k),complex)
    for p in((0,0),(0,1),(1,1)): f[('D',)+p]=t(k,k)
    return f
def solve(G,J,n,z,rng,x0=None,it=300,real=False):
    x=x0 if x0 is not None else (rng.normal(size=n)+(0 if real else 1j)*rng.normal(size=n))
    mu=1.
    r=np.array(G(x,z),complex); 
    for _ in range(it):
        A=np.array(J(x,z),complex); AH=A.conj().T
        dx=np.linalg.solve(AH@A+mu*np.eye(n),-AH@r); xn=x+dx; rn=np.array(G(xn,z),complex)
        if np.linalg.norm(rn)<np.linalg.norm(r): x,r=xn,rn; mu=max(mu/5,1e-14)
        else: mu*=4
        if np.linalg.norm(r)<1e-13: break
    return x,np.linalg.norm(r)
