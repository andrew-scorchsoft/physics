"""D395: exact Berezin orbit sign, weighted Ward and finite saturated-face census."""
from fractions import Fraction as F
from itertools import product
from math import factorial
import sympy as s

# Exterior polynomials; bit 0...7 is theta, 8...15 is q.
def mul(a,b):
    out={}
    for x,c in a.items():
        for y,d in b.items():
            if x&y: continue
            sg=(-1)**sum((y&((1<<j)-1)).bit_count() for j in range(16) if x>>j&1)
            out[x|y]=out.get(x|y,0)+sg*c*d
    return {k:v for k,v in out.items() if v}
def add(*polys):
    out={}
    for p in polys:
        for k,v in p.items(): out[k]=out.get(k,0)+v
    return {k:v for k,v in out.items() if v}
def scale(p,a):return {k:v*a for k,v in p.items() if v*a}
def deriv(p,j):
    return {k^(1<<j):(-1)**((k&((1<<j)-1)).bit_count())*v for k,v in p.items() if k>>j&1}
def exp(p):
    ans=term={0:F(1)}
    for k in range(1,9):
        term=scale(mul(term,p),F(1,k));ans=add(ans,term)
    return ans

theta=[{1<<j:F(1)} for j in range(8)]
q=[{1<<(j+8):F(1)} for j in range(8)]
E=exp(add(*(mul(theta[i],q[i]) for i in range(8))))
Einv=exp(scale(add(*(mul(theta[i],q[i]) for i in range(8))),-1))
assert mul(E,Einv)=={0:F(1)}
top_theta=(1<<8)-1
top_all=(1<<16)-1
assert E[top_all]==1  # sign (-1)^(8*7/2)=+1
M=s.Matrix([[2 if i==j else (i+j+1 if j==i+1 else 0) for j in range(8)] for i in range(8)])
Minv=M.inv()
old_exp=exp(add(*(scale(mul(theta[i],q[j]),F(Minv[j,i])) for i in range(8) for j in range(8) if Minv[j,i])))
assert old_exp[top_all]==F(1,int(M.det()))
assert old_exp[top_all]!=int(M.det())
print("Berezin shift matrix determinant", M.det(), "physical old-chart coefficient",old_exp[top_all])

# Weighted Ward reconstruction: B_a=(partial_theta_a-q_a)I.
B0={top_all:F(7,5)}  # formal local defect with δ^8(q) output
I=add(scale(E,3),B0,{(1<<0)|(1<<2)|(1<<9)|(1<<10):F(2,3)})
D=[add(deriv(I,j),scale(mul(q[j],I),-1)) for j in range(8)]
K=mul(Einv,I)
T=add(*(mul(theta[j],mul(Einv,D[j])) for j in range(8)))
Euler={k:v*(k&top_theta).bit_count() for k,v in K.items() if k&top_theta}
assert T==Euler
rec=add({k:v for k,v in K.items() if not k&top_theta},{k:v/F((k&top_theta).bit_count()) for k,v in T.items()})
assert mul(E,rec)==I
# Integrated Ward on pure formal defect q^8, but missing fixed slice.
assert all(not mul(q[j],{top_all^top_theta:F(7,5)}) for j in range(8))
assert not any(not(k&top_theta) for k in B0)
print("weighted Ward reconstruction and integrated-Ward false shortcut passed")

# Raw numerator counting. Quarter/eighth field grading. Bound by grade 1,
# allow only physically realisable CP balance and sufficient odd saturation.
for n in (0,2,4):
    for kind in ("r","h"):
        rows=[]
        for w,c,m,l,x,j in product(range(5),range(5),range(3),range(3),range(3),range(min(n,2)+1)):
            if 2*(w+c)+3*(m+l)+4*(x+j)>8: continue
            if (w+m)%2 or l<m or (l-m)%2: continue
            if kind=="r" and w<1: continue
            if kind=="h" and c<1: continue
            a=F(w-l,2)-j
            b=F(c,2)+F(l-m,4)
            assert b>-3 and n+5+a>-1
            if kind=="r":
                margin=n+2+a-b
            else:
                margin=min(b+2,n+4+a-b)
            assert margin>0,(n,kind,w,c,m,l,x,j,a,b)
            rows.append((margin,w,c,m,l,x,j,a,b))
        print(f"n={n} {kind}: {len(rows)} overcounted allowed classes; minimum face margin {min(rows)[0]}")
# Borderline countermodel not in smooth r flow census.
r,h,H=s.symbols("r h H",positive=True)
for n in (0,2,4):
    J=r**(n+5)*h**4*s.exp(-r*r-r*h)
    flux=s.integrate(J,(h,0,s.oo))
    assert s.simplify(flux-24*r**n*s.exp(-r*r))==0
    assert s.limit(flux,r,0,dir='+')==(24 if n==0 else 0)
    diagonal=s.integrate(J,(h,0,1/r))
    expected=r**n*s.exp(-r*r)*(24-65/s.E)
    assert s.simplify(diagonal-expected)==0
# Absolute derivative diverges logarithmically at the n=0 corner:
# change h=u/r => r*int |∂r J| dh -> int u^4 e^-u |5-u|du > 0.
u=s.symbols("u",positive=True)
const=s.integrate(u**4*s.exp(-u)*(5-u),(u,0,5))+s.integrate(u**4*s.exp(-u)*(u-5),(u,5,s.oo))
assert s.simplify(const-6250*s.exp(-5))==0
print("borderline 24, diagonal 24-65/e, absolute derivative coefficient",const)

# Direct polarised angular moment and h-integral test for D394 pair countermodel.
# r j² is a *shared* connected pair (two hard photons).
# Base measure after h integration: r² exp(-r²), angular source coefficient
# r^(2k)/(2k+1)!; normalise by that row and its mean r.
def int_r(p): return s.gamma(s.Rational(p+1,2))/2
for k in (0,1,2):
    base=int_r(2+2*k)/factorial(2*k+1)
    m=int_r(3+2*k)/int_r(2+2*k)
    numer=(-6*int_r(3+2*k)+6*int_r(1+2*k))/factorial(2*k+1)
    if k:numer+=int_r(1+2*k)/factorial(2*k-1)
    y=s.simplify(numer/(base*m))
    assert y==(s.Rational(8,3) if k==2 else 0)
    print("shared pair", k, y)
A,B,C,D,E,Fcoef=-6,0,0,0,1,6
assert B+2*C+4*E==4 and Fcoef-2*D+2*E==8
