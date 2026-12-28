# Derives the G4 weights: right to fourth order in the length of the ray, for any smooth tide, from Jacobi determinants with a general tide.
# r0,r1,r2: R_kk and its derivatives along the ray, s: shear part (Weyl). Columns of each list: r0, r2, r0^2, s^2.
# any curved spacetime: thin interval = interval of a plane wave, Jacobi eq E''=-A E, A=diag(R/2+s, R/2-s) to order eps^4
import sympy as sp, json, itertools
w,z,e,r0,r1,r2,sg=sp.symbols('w z e r0 r1 r2 s'); H=sp.Rational(1,2)
def tr(h): h=sp.expand(h); return sum(h.coeff(e,i)*e**i for i in range(5))
def ser(h): return tr(sp.series(h,e,0,5).removeO())
def det(f,t):   # det E(f->t)/(t-f)^2 as series, polynomials
    L=t-f; out=1
    for sig in(1,-1):
        A=lambda u:e**2*(r0/2+sig*sg)+e**3*r1*(u-H)/2+e**4*r2*(u-H)**2/2
        u,v=sp.symbols('u v'); E0=u-f
        i1=lambda F:sp.integrate(sp.expand((sp.Symbol('T')-u)*F),(u,f,sp.Symbol('T')))
        E1=sp.expand(-i1(tr(A(u)*E0))).subs(sp.Symbol('T'),u); E2=sp.expand(-i1(tr(A(u)*E1))).subs(sp.Symbol('T'),u)
        E=tr(E0+E1+E2).subs(u,t); out=tr(out*sp.cancel(sp.together(E/L)))
    return out
dxy=det(sp.Integer(0),sp.Integer(1))
def cfun(f,t):  # c(f,t)=6 int s(1-s) D
    zz=f+(t-f)*z; D=ser(sp.sqrt(det(f,zz)*det(zz,t)/ (dxy if (f==0 and t==1) else det(f,t)))); return D
Dw=ser(sp.sqrt(det(sp.Integer(0),w)*det(w,sp.Integer(1))/dxy))
C=tr(6*sp.integrate(sp.expand(w*(1-w)*Dw),(w,0,1)))
c0w=tr(6*sp.integrate(sp.expand(z*(1-z)*cfun(sp.Integer(0),w)),(z,0,1))); cw1=tr(6*sp.integrate(sp.expand(z*(1-z)*cfun(w,sp.Integer(1))),(z,0,1)))
X=ser(sp.sqrt(C/dxy)); mon=[(2,r0),(4,r2),(4,r0**2),(4,sg**2)]
row=lambda q:[q.coeff(e,o).coeff(m) if m!=r2 else q.coeff(e,4).coeff(r2) for o,m in mon]
print('det',sp.collect(dxy,e)); print('X',sp.collect(X,e),row(X)); print('1/R check -> R = 1 -',sp.collect(ser(1/X),e))
T={}
for j,k in[(1,0),(2,0),(3,0),(4,0),(5,0),(1,1),(2,1),(2,2),(3,1),(3,2),(6,0)]:
    q=0
    for a,b in((j,k),(k,j)):
        P=tr(w*(1-w)*Dw)
        for _ in range(a): P=tr(P*w**2*c0w)
        for _ in range(b): P=tr(P*(1-w)**2*cw1)
        q+=sp.integrate(P,(w,0,1))/2
    q=q/q.subs(e,0); q=ser(q*ser(C**-(1+j+k))); T[j,k]=row(q); print((j,k),T[j,k],q.coeff(e,3))
b4={(1,0):sp.Rational(-3213,32),(2,0):sp.Rational(825,8),(3,0):sp.Rational(-3575,96)}
print('T4 residual',[sum(b4[q]*T[q][i] for q in b4)-row(X)[i] for i in range(4)])
s=[(1,0),(2,0),(3,0),(2,2)]; A=sp.Matrix([T[q] for q in s]).T; b=A.LUsolve(sp.Matrix(row(X))); print('G4',1-sum(b),dict(zip(s,b)))
