"""Referee 1. Re-derives the five G4 fractions with exact algebra and NON-diagonal, non-commuting tides.
Tide along the unit ray: A(w) = e^2 A0 + e^3 A1 x + e^4 A2 x^2/2, x = w-1/2, each Ai a free symmetric 2x2 matrix.
Route (not the builder's): E(t,s) by Volterra iteration as a matrix, then log b = 1/2 tr log, all in exact polynomials in w."""
import sympy as sp
w,v,s,t,e=sp.symbols('w v s t e'); Q=sp.Rational
A=[sp.Matrix(2,2,[sp.Symbol(f'{n}11'),sp.Symbol(f'{n}12'),sp.Symbol(f'{n}12'),sp.Symbol(f'{n}22')]) for n in 'abc']
x=v-Q(1,2)
A2,A3,A4=A[0],A[1]*x,A[2]*x**2/2
I=sp.eye(2)
vol=lambda M,up:M.applyfunc(lambda f:sp.integrate(sp.expand((up-v)*f),(v,s,up)))
# E = (t-s)I - int (t-v) A(v) E(v,s) dv
E0=(v-s)*I
F2=-vol(A2*E0,t); F3=-vol(A3*E0,t); F4=-vol(A4*E0,t)-vol(A2*F2.subs(t,v),t)
div=lambda f:sp.cancel(sp.together(sp.expand(f))/(t-s))
H2,H3,H4=[M.applyfunc(div) for M in(F2,F3,F4)]
# log[b/(t-s)] by order in e
l2=sp.expand(H2.trace()/2); l3=sp.expand(H3.trace()/2); l4=sp.expand(H4.trace()/2-(H2*H2).trace()/4)
def ser(c2,c3,c4): # exp(e^2 c2+e^3 c3+e^4 c4) -> dict of orders
    return [sp.Integer(1),0,c2,c3,sp.expand(c4+c2**2/2)]
def mul(a,b): return [sp.expand(sum(a[i]*b[o-i] for i in range(o+1))) for o in range(5)]
def pw(a,p): p=Q(p); return _pw(a,p)
def _pw(a,p):  # a[0]=1, power p, orders to 4 (a[1]=0)
    return [sp.Integer(1),0,sp.expand(p*a[2]),sp.expand(p*a[3]),sp.expand(p*a[4]+p*(p-1)/2*a[2]**2)]
at=lambda l,f,u:l.subs({s:f,t:u},simultaneous=True)
def ratio(f,m,u): # [b(m,f) b(u,m)/b(u,f)] / flat, as a series
    return ser(*[sp.expand(at(l,f,m)+at(l,m,u)-at(l,f,u)) for l in(l2,l3,l4)])
def c(f,u):  # needle volume factor of a sub-ray
    z=sp.Symbol('z'); r=ratio(f,f+(u-f)*z,u); return [sp.expand(6*sp.integrate(sp.expand(z*(1-z)*k),(z,0,1))) if k!=0 else 0 for k in r]
O,N=sp.Integer(0),sp.Integer(1)
C=c(O,N); lo=[at(l,O,N) for l in(l2,l3,l4)]
X=mul(pw(C,Q(1,2)),ser(*[-k for k in lo]))      # sqrt(c)/b(1,0)
c0,c1,dens=c(O,w),c(w,N),ratio(O,w,N)
def q(j,k):
    tot=[0]*5
    for a,b in((j,k),(k,j)):
        p=mul(dens,mul(pw(c0,a),pw(c1,b)))
        g=[sp.integrate(sp.expand(w**(1+2*a)*(1-w)**(1+2*b)*f),(w,0,1)) if f!=0 else 0 for f in p]
        tot=[y+z/g[0]/2 for y,z in zip(tot,g)]
    return mul(tot,pw(C,-(1+j+k)))
# invariants: r0=tr A0, r2=tr A2, r0^2, and s2=tr(tracefree A0)^2/2
r0=A[0].trace(); r2=A[2].trace(); s2=(A[0]*A[0]).trace()/2-r0**2/4
def row(S):
    al,be,ga,de=sp.symbols('al be ga de')
    eqs=sp.Poly(sp.expand(S[2]-al*r0),*sum([list(set(m)) for m in A],[])).coeffs()
    eqs+=sp.Poly(sp.expand(S[4]-be*r2-ga*r0**2-de*s2),*sorted(set(sum([list(m) for m in A],[])),key=str)).coeffs()
    sol=sp.solve(eqs,[al,be,ga,de],dict=True); assert len(sol)==1
    print('   e^3 term:',sp.factor(S[3])); return [sol[0][i] for i in(al,be,ga,de)]
print('X      ',xr:=row(X),flush=True)
pats=[(1,0),(2,0),(3,0),(2,2)]; T={}
for p in pats: T[p]=row(q(*p)); print('q',p,T[p],flush=True)
M=sp.Matrix([T[p] for p in pats]).T; print('determinant of the 4x4 system',M.det())
b=M.LUsolve(sp.Matrix(xr)); print('constant',1-sum(b),' weights',dict(zip(pats,b)))
want=[Q(9251,192),Q(-2217,16),Q(3795,28),Q(-19305,448),Q(-715,672)]
print('agrees with G4:',[1-sum(b)]+list(b)==want)
