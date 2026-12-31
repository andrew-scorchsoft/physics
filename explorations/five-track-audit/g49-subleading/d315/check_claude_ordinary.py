"""Item 4: ordinary order. Exact, own implementation."""
import sympy as sp
n,j,x,t=sp.symbols('n j x t',positive=True); R=sp.Rational
rf=lambda z,k: sp.gamma(z+k)/sp.gamma(z)
# monomial r^p h^g z^d (j^2)^u : physical C and separated R computed as integrals, not by the quoted closed forms
def ang(d,u,N): # ratio of (j^2)^N coefficient, source power r^(2N-2u-?)
    k=2*N-2*u-d
    return None if k<0 else sp.factorial(2*N+1)/(sp.factorial(k)*(2*N-2*u+1))
def C(p,g,d,u,N):
    a=ang(d,u,N)
    if a is None: return 0
    # radial power: leading r^(2N+5) h^2 ; insertion r^p h^g, z^d=j^d r^d cos^d, source power 2N-2u-d from exp
    pw=lambda e:sp.gamma(R(e+1,2))/2
    lead=pw(2*N+2)*2; ins=pw(2*N-2*u+5+p-3-g)*sp.gamma(3+g)
    return sp.nsimplify(sp.simplify(a*ins/lead))
def Rs(p,g,d,u,N):
    a=ang(d,u,N)
    if a is None: return 0
    return a*sp.factorial(2*N-2*u+5+p)/sp.factorial(2*N+5)
def interp(q):
    pts=range(2*q+1); at=R(q-3,2); P=lambda z:sp.rf(2*z+6-q,q); ws=[]
    for i in pts:
        w=P(i)/P(at)
        for k in pts:
            if k!=i: w*=(at-k)/sp.Integer(i-k)
        ws.append(sp.nsimplify(w))
    return ws
for q in (1,2):
    W=interp(q); print("q",q,"weights",W); cnt=0
    for m in range(0,2*q+1):
        for u in range(m//2+1):
            d=m-2*u
            for g in range(0,2*q-m+1):
                # equality class: power of r after chi: p' = p-g-2u... choose total grade t^q: physical integrand ~ r^(-q) relative
                p=g-q+2*u          # r^p h^g z^d j^2u with z^d ~ r^d ; relative radial power -q (+d+2u sources)
                ex=sum(w*Rs(p,g,d,u,i) for i,w in enumerate(W))
                fac=sp.rf(3,q)
                for N in range(5):
                    den={1:sp.Integer(N+1)/1,2:R(2*N+1,2)}[q]
                    norm=sp.gamma(N+2)/sp.gamma(N+R(3,2)) if q==1 else 1
                    c=C(p,g,d,u,N)/norm
                    # C should equal polynomial + fac*ex/den ; test residue by clearing: collect
                    globals().setdefault('tab',{}).setdefault((q,m,u,g),[]).append(sp.simplify(c-fac*ex/den))
                vals=tab[(q,m,u,g)]
                # remainder must be polynomial of degree <= m-1 : (m)th finite difference zero (m>=1), zero if m=0
                v=vals[:]
                for _ in range(m): v=[sp.simplify(b-a) for a,b in zip(v,v[1:])]
                assert all(sp.simplify(e)==0 for e in v),(q,m,u,g,vals); cnt+=1
    print("  equality-class monomials verified:",cnt)
# products before saturation: (1/2)(q h)^2 -> <h^2>/2=6/r^2 , reduced-first square (3/r)^2/2=9/2
print("product then saturate:",R(1,2)*sp.gamma(5)/sp.gamma(3),"reduced then square:",R(9,2))
# stationary comparison: general half-order cubic
B_,Cc,Ee=sp.symbols('B C E')
y=lambda n,A,F,D:A+(n+2)*B_+2*n*Cc+(2*n*D+2*n*(2*n+1)*Ee+F)/(n+1)
A,F,D,c,e0=sp.symbols('A F D c e0')
Ustar=B_/8+Cc/4+Ee/2
sol=sp.solve([y(0,A,F,D)+e0,y(1,A,F,D)+e0-c],[A,F],dict=True)[0]
tgt=sp.factor((y(2,A,F,D)+e0-2*c).subs(sol)); print("target/m2 given two zeros and affine e_n=e0-c n :",tgt, "; with U*=0:",sp.factor(tgt.subs(B_,sp.solve(Ustar,B_)[0])))
L=(F-2*D+2*Ee).subs(sol); print("L =",sp.factor(L)," with U*=0:",sp.factor(L.subs(B_,sp.solve(Ustar,B_)[0])))
# control insertion z(r/2-1/r): C=1/2, D=-1
print("D313 countermodel U*:",Ustar.subs({B_:0,Cc:R(1,2),Ee:0}),"j^3 (violates saddle)")
g=sp.symbols('g',positive=True)
print("BPS series:",sp.series(-2*sp.pi/g*(1-sp.cos(sp.sqrt(g)*j/(2*sp.sqrt(sp.pi)))),g,0,3))
d2=lambda f:sp.simplify(f(2)-2*f(1)+f(0)); print("D2 n^2*(-1/12pi):",d2(lambda n:-sp.Integer(n)**2/(12*sp.pi)),"12*D2[1/(n+1/2)]:",12*d2(lambda n:1/(n+R(1,2))))
# leading soft theorem: coefficient f=exp(2 pi i tau) tau2^-2 (1+k tau2^-1/2); (d_tau - i w/(2 tau2)) f/(2 pi i f)
T2,kap,wt=sp.symbols('tau2 kappa w',positive=True)
lf=-2*sp.pi*T2-2*sp.log(T2)+sp.log(1+kap/sp.sqrt(T2)); dt=sp.diff(lf,T2)/(2*sp.I)+wt/(2*sp.I*T2)
rat=sp.simplify(dt/( 2*sp.pi*sp.I)*2) # d_tau = (d1 - i d2)/2, phase part contributes equally
print("D_tau f/(2 pi i f) at large tau2:",sp.series(sp.simplify((sp.I*2*sp.pi/2 + sp.diff(lf,T2)/(2*sp.I)+wt/(2*sp.I*T2))/(2*sp.pi*sp.I)).subs(T2,1/x**2),x,0,3))
assert sp.simplify(tgt.subs(B_,sp.solve(Ustar,B_)[0])+2*c/3)==0 and interp(1)==[5,-7,3]

# ---- trade the separated curvature for the half-order saddle, arbitrary e_n ----
"""Trade the separated slopes for the half-order saddle: arbitrary e_n, no affinity assumed."""
import sympy as sp
A,B,C,D,E,F,e0,e1,e2,y,c=sp.symbols('A B C D E F e0 e1 e2 y c')
Y=lambda n:A+(n+2)*B+2*n*C+(2*n*D+2*n*(2*n+1)*E+F)/sp.Integer(n+1)
s=sp.solve([Y(0)+e0,Y(1)+e1],[A,F],dict=True)[0]; p2=B+2*C+4*E
assert sp.expand((Y(2)+e2).subs(s)-(2*p2+3*e2-4*e1+e0)/3)==0
assert sp.expand((F-2*D+2*E).subs(s)-2*(p2+e1-e0))==0
print("c_half/m2=(2 p2+3 e2-4 e1+e0)/3 ; L=2(p2+e1-e0). Verified for general A..F")
f=sp.exp(-c*y)/sp.sqrt(y); print("half-power forcing:",sp.simplify(y**2*(sp.diff(f,y,2)-c**2*f)*sp.exp(c*y)))
