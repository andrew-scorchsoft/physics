"""Theorem 1, both parities, l symbolic, from the tensor components (not from anybody's reduced formulas).
A tensor harmonic is stored as its orthonormal-frame radial coefficients; Q comes from Lemma 1 plus the moving edge.
Test functions are pairs of powers p=r^a, r^b with a,b symbolic (bilinear forms, R=1), so every power series is covered.  Seconds."""
import sympy as sp
r,l,a,b=sp.symbols('r l a b',positive=True); L=l*(l+1); M=L-2; D=lambda f:-sp.diff(f,r,2)+L*f/r**2
beta=(1-r**2)/2; S=sp.simplify
def odd(p):   # list of (component, angular weight): sum weight*c1*c2 = oint k.k'
    return [(p/r**2,2*L),(2/M*sp.diff(r*p,r)/r**2,L*M/2)]
def even(p):
    q=sp.diff(r*sp.diff(p,r),r)/L-p/(2*r)
    return [(p/r**3,1),(sp.diff(p,r)/(L*r**2),2*L),(-p/(2*r**3),2),(2/M*q/r**2,L*M/2)]
dot=lambda A,B:sum(w*x*y for (x,w),(y,_) in zip(A,B))
def integ(e):  # int_0^1 of a sum of powers; all exponents > -1 is assumed (true for l>=2)
    e=sp.expand(sp.powsimp(sp.expand(e))); t=0
    for u in sp.Add.make_args(e):
        k=sp.simplify(r*sp.diff(u,r)/u); t+=S(u/r**k)/(k+1)
    return t
p,q=r**a,r**b; at=lambda e:S(e.subs(r,1))
for name,T,N in(('odd',odd,2*L/M),('even',even,2/(L*M))):
    # K_ij data: Q = 1/2 int beta K.K (+ tilt of the edge in time, even only)
    Q=integ(beta*r**2*dot(T(p),T(q)))/2
    if name=='odd':
        K=N/2*integ(beta*(sp.diff(p,r)*sp.diff(q,r)+L*p*q/r**2)); X=N/2*integ(p*q)
    else:
        Q-=sp.Rational(1,2)/(l*(l-1)); K=N/2*integ(beta*D(p)*D(q))
        X=N/2*integ((sp.diff(p,r)-(l+1)*p/r)*(sp.diff(q,r)-(l+1)*q/r))
    print(name,'K_ij data  Q-K-claimed =',S(Q-K-X))
    # metric data: (2) with |dh|^2 = h.(-lap h)+lap(h^2)/2, -lap h <-> D p.  phi=Dp/2 or p/2.
    hh=dot(T(p),T(q)); sym=(dot(T(p),T(D(q)))+dot(T(q),T(D(p))))/2
    Q=integ(beta*r**2*sym)/8+(at(hh)-3*integ(r**2*hh))/16
    A=T(p);B=T(q)
    nn=(A[0][0]*B[0][0] if name=='even' else 0); nA=(A[1][0]*B[1][0]*2*L if name=='even' else A[0][0]*B[0][0]*2*L)
    Q-=at(nn+nA)/8                        # nA already carries the factor 2 of 2 h_nA^2
    if name=='even':
        J=lambda f:at((sp.diff(f,r)+f/r)/2); Q+=J(p)*J(q)/(2*M)
        K=N/8*integ(beta*(sp.diff(D(p),r)*sp.diff(D(q),r)+L*D(p)*D(q)/r**2))
    else: K=N/8*integ(beta*D(p)*D(q))
    print(name,'metric data Q-K =',S(Q-K))
