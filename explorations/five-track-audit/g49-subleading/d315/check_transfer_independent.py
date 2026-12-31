"""Independent D315 audit. No imports from the project. SymPy."""
from math import factorial as f
from sympy import (symbols, expand, Rational as R, Matrix, pi, factorial, gamma,
                   exp, Poly, diff, simplify, cancel, eye, kronecker_product,
                   cos, sqrt, series, limit, binomial, I)
n, j, t, z = symbols('n j t z')
# Derive angular average from monomial integral dy/2 for j along the polar axis.
# Input r^p y^d j^m (Hr)^b. The bulk values are already divided by m_n at grade 1.
def leading(k):
    return R(1,f(2*k+1))
def both(q,k,p,m,d,b):
    a=2*k-m
    if a<0:return 0,0
    ang=R(1,f(a)*(a+d+1))/leading(k)
    bulk=ang*f(b+2)/2 * gamma(R(3+a+p,2))/gamma(k+R(3+q%2,2))
    sep=ang*f(5+a+p+b)/f(5+2*k)
    return bulk,sep
def fit(vals,x):
    # Newton forward differences
    out=0; order=0
    while vals:
        out+=vals[0]*binomial(x,order)
        vals=[b-a for a,b in zip(vals,vals[1:])]
        order+=1
    return out
weights=[[5,-7,3],[R(i,128) for i in [525,-1470,2268,-1650,455]]]
for q in [1,2]:
    star=R(q-3,2)
    count=0
    # Widen beyond the physical list, including every p,m allowed by the two bounds
    for m in range(2*q+1):
        for p in range(m-q,3*q+1-m,2):
            for d in range(m,-1,-2):
                for b in range(2*q+1-m if p==m-q else 2):
                    vals=[both(q,k,p,m,d,b) for k in range(10)]
                    raw=[(k-star)*a for k,(a,_) in enumerate(vals)]
                    assert fit(raw[:2*q+1],9)==raw[9]
                    residue=fit(raw,star)
                    if p!=m-q:
                        assert residue==0
                        continue
                    sep=[v for _,v in vals]
                    den=lambda k: (2*k+5)*(2*k+4 if q==2 else 1)
                    top=[v*den(k) for k,v in enumerate(sep)]
                    assert fit(top[:2*q+1],9)==top[9]
                    assert fit(top,star)/den(star)==sum(a*b for a,b in zip(sep,weights[q-1]))==residue/(3 if q==1 else 12)
                    count+=1
    print('Checked extreme moments',q,count)
# Derive separated Taylor coefficients by double Laplacian on trivariate polynomial,
# not the radial moment table. Set h=1 by homogeneity and J along e_3.
P,Q,S,density=symbols('P Q S density')
x,y,v=symbols('x y v')
def top(F):
    # ∆^2 /120 at v=0 from its Taylor polynomial
    lap=lambda F:sum(diff(F,X,2) for X in (x,y,v))
    return simplify(lap(lap(F)).subs({x:0,y:0,v:0})/120)
rho=x*x+y*y+v*v
A=rho+2*v+1
ans=density-2*(P*n*(2*n+1)+4*n*Q+10*S)/(2*n+5)
for k in [0,1,2,3,4,7]:
    base=top(A**(k+2))
    change=top((P+Q*v+S*rho)*A**(k+1))
    assert base==R(f(2*k+5),120*f(2*k+1))
    assert simplify(density-2*(k+2)*change/base-ans.subs(n,k))==0
assert simplify(3*ans.subs(n,-1)-(3*density-2*P+8*Q-20*S))==0
l=symbols('l')
assert cancel(ans.subs({P:2*z,Q:5*z-2*l,S:3*z-2*l,density:8*(z-l)})+4*z*(n+1))==0
assert cancel(ans.subs({P:0,Q:l,S:l,density:4*l}))==0
print('Relative h coefficient',ans)
# BPS. Polynomial basis r^p j^m y^d. Rather than expanding around the saddle,
# recover n^2 and n^3 in C_2 straight from moments.
B,C,D,E,F,G,K,U,V=symbols('B C D E F G K U V')
r,h,a=symbols('r h a')
half=B*r**3+C*r**2*j*a+D*r*j**2
low=E*r+F*j*a
ordinary=G*r**4+K*r**3*j*a+U*r**2*j**2+V*r**2*j**2*a**2+z*r*j**3*a
def moment2(k):
    allterms=Poly(ordinary+half**2/2+half*low,r,j,a)
    return sum(co*both(2,k,p,m,d,0)[0] for (p,m,d),co in allterms.terms())
vals=[moment2(k) for k in range(5)]
basis=Matrix([[k**j0 for j0 in range(4)] for k in range(4)])
coef=basis.inv()*Matrix(vals[:4])
assert expand(sum(co*4**i for i,co in enumerate(coef))-vals[4])==0
assert expand(coef[3]-(B+2*C+4*D)**2/2)==0
assert expand((coef[2]-(G+2*K+4*(U+V)+8*z)-4*(3*B/4+C+D)**2).subs(B,-2*C-4*D))==0
angle=-2*pi/t**2*(1-cos(t*j/(2*sqrt(pi))))
assert series(angle,t,0,6).removeO()==-j**2/4+j**4*t**2/(192*pi)-j**6*t**4/(23040*pi**2)
assert 12*sum(w/(k+R(1,2)) for k,w in enumerate([1,-2,1]))==R(64,5)
print('BPS via highest two n powers passed')
# IR. A complex nonzero decomposable two-form has rank two.
a=Matrix([1,I,0,2]);b=Matrix([2,0,I,3]);F=a*b.T-b*a.T
assert kronecker_product(Matrix([[0,1],[-1,0]]),F).rank()==4
assert simplify(top(exp(j*j+2*j*v+rho))/exp(j*j)-R(1,2)-2*j**2/3-2*j**4/15)==0
assert series(R(15,2)*top(exp(j*j+2*j*v+rho)),j,0,6).removeO()==R(15,4)+R(35,4)*j**2+R(63,8)*j**4
print('Spin products via Laplacian passed')
T,s,e=symbols('T s e',positive=True)
# The product factor at u=0 follows from a two-parameter gamma integral
# ∫ h^(-4) P4(Ah)P4(Bh)dh, both axis values zero.
X,Y=symbols('X Y',positive=True)
prim=(X*Y/(X+Y))**3/18
assert simplify(diff(prim,X,Y)-R(24,36)*X**3*Y**3/(X+Y)**5)==0
assert simplify(R(15,8)*prim.subs({X:1/(4*T),Y:1/(4*s)})-R(5,3072)/(T+s)**3)==0
assert -limit(e*R(15,4)*2**(-6+2*e)*gamma(-3+e)/gamma(6-e),e,0)==R(1,12288)
print('Two unequal cuts and phase threshold passed')
# Positive integral counts and connected weights, then every unordered pair.
from itertools import combinations_with_replacement
def eligible(grade):
    for tau in range(-1,grade//2+1):
        for odd in range(0,9,2):
            for lam in range(odd+1):
                mu=odd-lam
                for m in range(grade+3):
                    even=(4*grade-8*tau-3*odd-4*m)//2
                    for chi in range(even+1):
                        w=even-chi
                        if tau==-1 and w+mu<2:continue
                        if (w+mu)%2 or (2*chi+mu-lam)%4:continue
                        yield w,chi,mu,lam,m,tau
for q in [1,2]:
    blocks=list(eligible(q))
    if q==2:
        blocks+=[tuple(i+j for i,j in zip(*pair)) for pair in combinations_with_replacement(eligible(1),2)]
    for w,chi,mu,lam,m,tau in blocks:
        if mu>lam or lam>8:continue
        b=R(chi,2)+R(lam-mu,4)
        p=R(w-lam,2)-b
        assert b.is_integer and b>=0 and p.is_integer and p-m==w+mu+2*tau-q
        assert p-m>=-q and p+m<=q-2*tau<=3*q
        if p-m==-q:assert b+m<=2*q
        if q==1 and p+m==3:assert tau==-1 and chi+lam+mu==0
print('Connected insertions and unsaturated pairs passed')
# Translation cut and derivative contact. Momentum heat cutoff T is fixed.
h,r,H,L,alpha=symbols('h r H L alpha',positive=True)
assert simplify(diff(-pi**3*r*h**3*exp(-r*h),h)-pi**3*h**2*exp(-r*h)/2*(2*r*r*h-6*r))==0
rate=r+1/(4*T)
heat=pi**3/2/(4*pi*T)**3*(3/T*2/rate**3-6/(4*T**2*rate**4))
assert simplify(heat-12*r/(1+4*T*r)**4)==0
assert simplify(3*2*pi*t**2*alpha/(16*pi**2*L)*4*pi**R(3,2)/t-3*sqrt(pi)*alpha*t/(2*L))==0
assert simplify(28*pi**4/15*(t/(4*pi**R(3,2)))**4-7*t**4/(960*pi**2))==0
print('Heat derivative, scalar boundary, unequal seagull and source rescaling passed')
