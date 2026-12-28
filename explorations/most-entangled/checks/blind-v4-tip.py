"""Tiny diamond, tips proper time 2R apart: constant E or B, second order. Sphere averages in Cartesian.
Also checks the closed formulas for second-order G_00 and R used in modes.py."""
import sympy as S, itertools
from math import prod
t,x,y,z,e,r=S.symbols('t x y z e r'); X=[t,x,y,z]; xs=X[1:]; R=S.symbols('R',positive=True); Z=S.Integer
eta=S.diag(-1,1,1,1)
def avg(p):  # sphere average of polynomial in x,y,z -> polynomial in r
    p=S.Poly(S.expand(p),x,y,z); o=0
    df=lambda n: prod(range(n,0,-2)) if n>0 else 1
    for (a,b,c),v in p.terms():
        if a%2 or b%2 or c%2: continue
        o+=v*r**(a+b+c)*S.Rational(df(a-1)*df(b-1)*df(c-1),df(a+b+c+1))
    return S.expand(o)
def ricci2(h):  # orders eps, eps^2 of Ricci (all lower) and scalar for eta+eps h, h_0mu=0
    g=eta+e*h; gi=eta-e*(eta*h*eta)+e**2*(eta*h*eta*h*eta)
    tr=lambda p: sum(S.expand(p).coeff(e,k)*e**k for k in range(3))
    dg=[[[S.diff(g[a,b],X[c]) for c in range(4)] for b in range(4)] for a in range(4)]
    low=[[[ (dg[d][b][c]+dg[d][c][b]-dg[b][c][d])/2 for c in range(4)] for b in range(4)] for d in range(4)]
    G=[[[tr(sum(gi[a,d]*low[d][b][c] for d in range(4))) for c in range(4)] for b in range(4)] for a in range(4)]
    Ric=S.zeros(4,4)
    for b in range(4):
        for c in range(b,4):
            v=sum(S.diff(G[a][b][c],X[a])-S.diff(G[a][b][a],X[c]) for a in range(4))
            v+=sum(G[a][a][d]*G[d][b][c]-G[a][c][d]*G[d][b][a] for a in range(4) for d in range(4))
            Ric[b,c]=Ric[c,b]=tr(v)
    sc=tr(sum(gi[a,b]*Ric[a,b] for a in range(4) for b in range(4)))
    return Ric,sc
eps=S.LeviCivita
EE=S.diag(1,2,-3); 
def hE():
    c=S.symbols('c1:4'); v=S.Matrix(xs); Ev=EE*v; xEx=(v.T*Ev)[0]; r2=x*x+y*y+z*z
    h=-t**2*EE+c[0]*r2*EE+c[1]*(v*Ev.T+Ev*v.T)+c[2]*xEx*S.eye(3)
    eq=[h.trace()]+[sum(S.diff(h[i,j],xs[i]) for i in range(3)) for j in range(3)]+[sum(S.diff(h[0,0],q,2) for q in xs)-S.diff(h[0,0],t,2)]
    co=[]; 
    for q in eq: co+=S.Poly(S.expand(q),*X).coeffs()
    sol=S.solve(co,c,dict=True)[0]; return h.subs(sol).applyfunc(S.expand)
def hB():
    k=S.symbols('k'); v=S.Matrix(xs)
    h=S.zeros(3,3)
    for i,j in itertools.product(range(3),repeat=2):
        h[i,j]=k*t*sum(eps(i,p,q)*xs[p]*EE[q,j]+eps(j,p,q)*xs[p]*EE[q,i] for p in range(3) for q in range(3))
    B=S.Matrix(3,3,lambda i,j: S.expand(sum(eps(i,p,q)*S.diff(h[q,j],xs[p],t) for p in range(3) for q in range(3))/2))
    s=S.solve(B[0,0]-EE[0,0],k)[0]; assert (B.subs(k,s)-EE)==S.zeros(3,3)
    return h.subs(k,s).applyfunc(S.expand)
def run(name,h3):
    h=S.zeros(4,4); h[1:,1:]=h3
    Ric,sc=ricci2(h)
    assert all(S.expand(q).coeff(e,1)==0 for q in Ric)
    R2=S.expand(sc.coeff(e,2)); Rc=Ric.applyfunc(lambda q:S.expand(q).coeff(e,2)); G2=(Rc-eta*R2/2).applyfunc(S.expand)
    # closed forms used in modes.py
    hh=(h3*h3).applyfunc(S.expand); q=hh.trace(); lap=lambda f:sum(S.diff(f,p,2) for p in xs)
    ddM=sum(S.diff(hh[i,j],xs[i],xs[j]) for i in range(3) for j in range(3))
    assert S.expand(R2-(S.Rational(3,8)*(lap(q)-S.diff(q,t,2))-ddM/2))==0
    hd=h3.diff(t); hdd=hd.diff(t)
    R3=S.Rational(3,8)*lap(q)+(h3*hdd).trace()/4-ddM/2
    assert S.expand(G2[0,0]-(R3-(hd*hd).trace()/4)/2)==0
    v=S.Matrix(xs)
    G00=avg(G2[0,0]); G0r=S.expand(avg(sum(G2[0,i+1]*xs[i] for i in range(3)))/r)
    Grr=S.expand(avg(sum(G2[i+1,j+1]*xs[i]*xs[j] for i in range(3) for j in range(3)))/r**2)
    # G1[h2] = -G2 : 2m'/r^2=-G00 ; 2 mdot/r^2=-G0r ; 2Phi'/r-2m/r^3=-Grr
    m=S.integrate(S.expand(-G00*r**2/2),(r,0,r)); assert S.expand(2*S.diff(m,t)+G0r*r**2)==0
    Phi=S.integrate(S.expand(r*(-Grr+2*m/r**3)/2),(r,0,r))
    # lower-cone ray trace; on ray t=-R+r. Work in Cartesian-homogeneous: n-dependence by writing x=r n
    n=S.symbols('n1:4'); sub={x:r*n[0],y:r*n[1],z:r*n[2]}
    back=lambda p: avg_n(p)
    def avg_n(p):
        p=S.Poly(S.expand(p),*n); o=0; df=lambda k: prod(range(k,0,-2)) if k>0 else 1
        for (a,b,c),v_ in p.terms():
            if a%2 or b%2 or c%2: continue
            o+=v_*S.Rational(df(a-1)*df(b-1)*df(c-1),df(a+b+c+1))
        return S.expand(o)
    H=h3.subs(sub,simultaneous=True).applyfunc(S.expand); N=S.Matrix(n)
    hnn=S.expand((N.T*H*N)[0]); hn=(H*N).applyfunc(S.expand)
    ray=lambda f:S.expand(S.expand(f).subs(t,-R+r))
    v1p=ray(hnn)/2; v1=S.integrate(S.expand(v1p),(r,0,r)); v1=S.expand(v1)
    # angular gradient on unit sphere of f(n) extended homogeneous-agnostic: grad_i f - n_i n.grad f ; use |n|=1 averages
    g=S.Matrix([S.diff(v1,q_) for q_ in n]); ng=S.expand((N.T*g)[0])
    ang=(g-N*ng).applyfunc(S.expand)                      # r * tangential gradient
    grad2=v1p**2+sum(a*a for a in ang)/r**2
    hv=ray(hnn)*v1p+sum(ray(hn[i])*ang[i] for i in range(3))/r
    two=avg_n(-grad2+2*hv+v1*ray(S.diff(hnn,t))-ray(sum(a*a for a in hn)))+ray(2*m/r-2*Phi)
    v2=S.integrate(S.expand(two/2),(r,0,r))
    ev=(name=='E')
    v1R=v1.subs(r,R); rho=-v1R if ev else Z(0)
    if not ev: assert S.expand(v1)==0
    rho2=avg_n(v1R*v1p.subs(r,R))-v2.subs(r,R)
    # area /(4 pi)
    at=lambda f:S.expand(f.subs(t,0).subs(r,R))
    trh=-hnn; tt=sum(H[i,j]**2 for i in range(3) for j in range(3))-2*sum(a*a for a in hn)+hnn**2
    ga=S.Matrix([S.diff(rho,q_) for q_ in n]); ga=(ga-N*(N.T*ga)[0]).applyfunc(S.expand)
    A2=2*R*rho2+avg_n(rho**2+R*rho*at(trh)+R**2*(rho*at(S.diff(trh,r))/2+at(trh)**2/8-at(tt)/4)+sum(a*a for a in ga)/2+R*sum(at(hn[i])*ga[i] for i in range(3)))
    # V4/(4 pi)
    V=2*(-S.integrate(S.expand(v2*r**2),(r,0,R))+(R**2*avg_n(v1R**2)/2 if ev else 0))
    dens=S.expand(-avg(q)/4+Phi+m/r)
    V+=S.integrate(S.expand(r**2*S.integrate(dens,(t,-(R-r),R-r))),(r,0,R))
    N2=(EE*EE).trace(); A2=S.factor(A2*4*S.pi/N2); V=S.factor(S.expand(V)*4*S.pi/N2)
    print(name,'dA =',A2,'* %s^2 ;  dV4 ='%name,V,'* %s^2 ; dA-3/R^2 dV4 ='%name, S.simplify(A2-3*V/R**2),'dA at fixed V4 same; m,Phi:',m,Phi)
run('E',hE()); run('B',hB())
