# Second-order area - (2/R) volume at the sphere r=R for METRIC data (zero momentum),
# from the explicit second-order Hamiltonian constraint, for given l (m=0).
# gamma = delta + e*h + e^2*j,  R[gamma]=0 through e^2.  Harmonics as in 1908.01800 (22).
import sympy as sp, sys
r,R,x,e=sp.symbols('r R x e',positive=True)
th=sp.symbols('theta')
def curvature_scalar_2nd(h):
    """h: 3x3 covariant comps in (r,x=cos theta,phi). returns (R1,R2,sqrt1,sqrt2) of delta+e h"""
    X=(r,x)
    g0=sp.diag(1,r**2/(1-x**2),r**2*(1-x**2)); gi=g0.inv()
    n=3
    def d(f,k): return sp.diff(f,X[k]) if k<2 else sp.Integer(0)
    # background Christoffels
    G=[[[sum(gi[a,s]*(d(g0[s,b],c)+d(g0[s,c],b)-d(g0[b,c],s)) for s in range(n))/2 for c in range(n)] for b in range(n)] for a in range(n)]
    G=[[[sp.simplify(G[a][b][c]) for c in range(n)] for b in range(n)] for a in range(n)]
    hm=(gi*h).applyfunc(sp.expand)      # h^a_b
    hu=(gi*h*gi).applyfunc(sp.expand)   # h^{ab}
    # D_c h_ab
    Dh=[[[d(h[a,b],c)-sum(G[s][c][a]*h[s,b]+G[s][c][b]*h[a,s] for s in range(n)) for c in range(n)] for b in range(n)] for a in range(n)]
    # C^a_bc = 1/2 g^{ad}(D_b h_dc + D_c h_db - D_d h_bc); g^{ad}=g0 - e h + ...
    L=[[[sp.expand((Dh[s][c][b]+Dh[s][b][c]-Dh[b][c][s])/2) for c in range(n)] for b in range(n)] for s in range(n)] # lower s
    C1=[[[sp.expand(sum(gi[a,s]*L[s][b][c] for s in range(n))) for c in range(n)] for b in range(n)] for a in range(n)]
    C2=[[[sp.expand(-sum(hu[a,s]*L[s][b][c] for s in range(n))) for c in range(n)] for b in range(n)] for a in range(n)]
    def DC(C):  # D_a C^a_bc - D_c C^a_ab  -> Ricci-like
        T=[sum(C[a][a][b] for a in range(n)) for b in range(n)]
        Ric=sp.zeros(n)
        for b in range(n):
            for c in range(n):
                t=0
                for a in range(n):
                    t+=d(C[a][b][c],a)
                    for s in range(n):
                        t+=G[a][a][s]*C[s][b][c]-G[s][a][b]*C[a][s][c]-G[s][a][c]*C[a][b][s]
                t-=d(T[b],c)-sum(G[s][c][b]*T[s] for s in range(n))
                Ric[b,c]=t
        return Ric
    Ric1=DC(C1); Ric2=DC(C2)
    for b in range(n):
        for c in range(n):
            Ric2[b,c]+=sum(C1[a][a][s]*C1[s][b][c]-C1[a][c][s]*C1[s][a][b] for a in range(n) for s in range(n))
    R1=sum(gi[a,b]*Ric1[a,b] for a in range(n) for b in range(n))
    R2=sum(gi[a,b]*Ric2[a,b]-hu[a,b]*Ric1[a,b] for a in range(n) for b in range(n))
    tr=sp.expand(hm.trace()); tr2=sp.expand((hm*hm).trace())
    return sp.simplify(R1),sp.expand(sp.simplify(R2)),tr/2,sp.expand(tr**2/8-tr2/4),hm
def Hs(l):
    """orthonormal-frame harmonics (r,theta,phi) as functions of x, times 'even' m=0 convention; norm int=1"""
    N=sp.sqrt(sp.Rational(2*l+1)/(4*sp.pi)); Y=N*sp.legendre(l,x)
    s=sp.sqrt(1-x**2); L=l*(l+1); la=(l-1)*(l+2)
    Yt=-s*sp.diff(Y,x)                       # dY/dtheta
    Xt=sp.simplify((1-x**2)*sp.diff(Y,x,2))  # Y_tt - cot Y_t
    def S(rr=0,rt=0,rp=0,tt=0,tp=0,pp=0): return sp.Matrix([[rr,rt,rp],[rt,tt,tp],[rp,tp,pp]])
    return dict(l0=S(rr=Y),t0=S(tt=Y/sp.sqrt(2),pp=Y/sp.sqrt(2)),
      e1=S(rt=Yt/sp.sqrt(2*L)),m1=S(rp=Yt/sp.sqrt(2*L)),
      e2=S(tt=Xt/2,pp=-Xt/2)*sp.sqrt(sp.Rational(2,L*la)),
      m2=S(tp=Xt/2)*sp.sqrt(sp.Rational(2,L*la)))
def tocoord(M):  # orthonormal (r,theta,phi) -> coordinate (r,x,phi)
    s=sp.sqrt(1-x**2); E=sp.diag(1,-r/s,r*s)   # dtheta = -dx/s
    return (E*M*E).applyfunc(sp.simplify)
def ang(f):  # integral over sphere
    f=sp.expand(sp.simplify(f))
    return sp.simplify(2*sp.pi*sp.integrate(f,(x,-1,1)))
def quad(l,comps):
    H=Hs(l); M=sp.zeros(3)
    for k,f in comps.items(): M+=f*H[k]
    h=tocoord(M)
    R1,R2,s1,s2,hm=curvature_scalar_2nd(h)
    Y=sp.legendre(l,x)
    c1=sp.simplify(ang(R1*Y)/ang(Y*Y)) # l-component of linear constraint
    F2=ang(R2+s1*R1)                   # second order part of sqrt(g)R
    V2=ang(s2)
    # area of r=const: 2-metric block
    q=sp.Matrix([[hm[1,1],hm[1,2]],[hm[2,1],hm[2,2]]]); t=q.trace(); A2=ang(t**2/8-(q*q).trace()/4)
    return c1,F2,V2,A2
