"""Chiral-tensor bubble of the MIXED amplitude, integrated off shell with the actual vertices.

Action: Aganagic-Park-Popescu-Schwarz (hep-th/9701166) eqs 2, 3, 11, preferred direction on the torus.
  L1 = -sqrt(-G) sqrt(1+z1+z1^2/2-z2),  L2 = -(1/4) Ht d5 B.
Vertices: V4 = quartic term of L1 with two external tensors; Vh = term of L1 linear in a tangent TT metric.
For the fixture L3 drops out (G_5rho = 0, and Ht1^Ht2 ~ p1^u^p2^u = 0).
Propagator <Ht Ht> = i N/l6^2, N = i l5 C + C^2, from the quadratic part of L1+L2 (Perry-Schwarz eq 17).
Scalar reference: the same L1 with G = eta + d phi d phi.  No cut condition is used anywhere.
Claims: total s^3 log m^2 ratio is 13 and the s^4/m^2 ratio is 45, sign included.  Nonzero exit on failure.
"""
import itertools, sys
from functools import reduce
import sympy as sp
from sympy import I, Rational as R
w,x=sp.symbols('w x',positive=True); n4,n5=sp.symbols('n4 n5',real=True); m2=sp.Symbol('m2',positive=True)
L=list(sp.symbols('l0:4')); q=sp.symbols('q0:4')
et=sp.diag(-1,1,1,1,1); pairs=list(itertools.combinations(range(5),2))
P=[w,0,0,0,0]; ell=L+[n4]; ellp=[-(a+b) for a,b in zip(ell,P)]
tr=lambda *a: reduce(lambda A,B:A*B,a).trace()
def numerator(k,k5,orient):                 # N^{IJ}, both indices up
    c=sp.zeros(10)
    for a,(m,n) in enumerate(pairs):
        for b,(s,t) in enumerate(pairs):
            for r in range(5):
                if len({m,n,r,s,t})==5: c[a,b]+=orient*sp.LeviCivita(m,n,r,s,t)*I*et[r,r]*k[r]
    g=sp.diag(*[et[m,m]*et[n,n] for m,n in pairs])
    return (I*k5*c+c*g*c).applyfunc(sp.expand)
def unit(J):
    M=sp.zeros(5); m,n=pairs[J]; M[m,n]=1; M[n,m]=-1; return M
u=sp.Matrix([0,0,1,I,0]); v=sp.Matrix([0,0,1,-I,0])
p1=sp.Matrix([w/2,w/2,0,0,0]); p2=sp.Matrix([w/2,-w/2,0,0,0])
F=lambda p:p*u.T-u*p.T
H1=F(p1)*(-I)/sp.sqrt(2); H2=F(p2)*I/sp.sqrt(2)      # Ht^{mu nu}=H^{mu nu 5} of the fixture
hl=(et*v)*(et*v).T
A=sp.zeros(10); B=sp.zeros(10)
for a in range(10):
    for b in range(10):
        ea,eb=unit(a),unit(b)
        A[a,b]=-R(1,2)*(tr(hl,ea,et,eb)+tr(hl,eb,et,ea))          # -(1/2) tr(h Ht eta Ht)
        Y=[et*H1,et*H2,et*ea,et*eb]; tt=lambda i,j:(Y[i]*Y[j]).trace()
        t22=8*(tt(0,1)*tt(2,3)+tt(0,2)*tt(1,3)+tt(0,3)*tt(1,2))   # polarised (tr^2)^2
        t4=sum(4*tr(Y[0],Y[p[0]],Y[p[1]],Y[p[2]]) for p in itertools.permutations((1,2,3)))
        B[a,b]=sp.expand(-(R(1,32)*t22-R(1,8)*t4))                # -(z1^2/8 - z2/2)
M=et*(H1*et*H2+H2*et*H1)*et; l=sp.Matrix(ell)
scalar=sp.expand(-R(1,2)*(l.T*hl*l)[0]*(l.T*M*l)[0])
def tensor(orient):
    N1,N2=numerator(ell,n5,orient),numerator(ellp,-n5,orient)
    X=(A*N2*B.T).applyfunc(sp.expand)
    return sp.expand(R(1,2)*sum(N1[i,j]*X[i,j] for i in range(10) for j in range(10)))
def bubble(N):                              # coefficient of -log m^2, and the inverse-mass terms
    sub=sp.expand(N.subs({L[i]:q[i]-x*P[i] for i in range(4)},simultaneous=True)); out={}
    for mon,c in sp.Poly(sub,*q).terms():
        if any(k%2 for k in mon): continue
        for i,k in enumerate(mon): c*=et[i,i]**(k//2)*sp.factorial2(k-1 if k else 0)
        out[sum(mon)//2]=out.get(sum(mon)//2,0)+c
    D=m2-w**2*x*(1-x)
    pre=sp.expand(sum(R((-1)**n,2**n*sp.factorial(n))*D**n*c for n,c in out.items()))
    ser=sum((w**2*x*(1-x)/m2)**j/sp.Integer(j) for j in range(1,6))
    return sp.expand(sp.integrate(pre,(x,0,1))),sp.expand(sp.integrate(sp.expand(pre*ser),(x,0,1)))
ok=True
def check(name,cond,info=''):
    global ok; ok&=bool(cond); print('PASS' if cond else 'FAIL',name,info)
check('no trace term for the external pair',sp.expand(tr(et,H1,et,H2))==0)
ls,ns=bubble(scalar)
for orient in (1,-1):
    lt,nt=bubble(tensor(orient))
    r=sp.simplify(lt.coeff(w,6)/ls.coeff(w,6))
    nx=sp.simplify((nt.coeff(w,8)/ns.coeff(w,8)).subs(m2,n4**2+n5**2))
    check('orientation %+d: s^3 log m^2 ratio 13'%orient,r==13,r)
    check('orientation %+d: s^4/m^2 ratio 45'%orient,nx==45,nx)
print('lower orders, frame dependent off shell:',sp.collect(lt-lt.coeff(w,6)*w**6,w))
sys.exit(0 if ok else 1)
