# Exact series in the curvature to sixth order, flat expanding universe (writes series6.json: coefficients and the T6 weights). Order 6 series with q1=0 (projective freedom), trees (j,k), using truncated polys in eps with exact rationals
import sympy as sp, pickle
w,v,e,q2,q3,q4,q5,q6=sp.symbols('w v e q2 q3 q4 q5 q6'); x=w-sp.Rational(1,2)
R=sp.ring([w,q2,q3,q4,q5,q6],sp.QQ)[0]; W,Q2,Q3,Q4,Q5,Q6=R.gens; O=6
def mul(a,b):
    r=[R(0)]*(O+1)
    for i in range(O+1):
        if a[i]!=0:
            for j in range(O+1-i):
                if b[j]!=0: r[i+j]+=a[i]*b[j]
    return r
X_=W-R(sp.Rational(1,2)); zero=R(0)
f=[R(1),zero,Q2*X_**2,Q3*X_**3,Q4*X_**4,Q5*X_**5,Q6*X_**6]
def inv(a):   # a0=1
    r=[R(1)]+[zero]*O
    for i in range(1,O+1): r[i]=-sum((a[j]*r[i-j] for j in range(1,i+1)),zero)
    return r
i1=inv(f); i2=mul(i1,i1); g=mul(i2,i2)
def integ(p):   # int_0^w
    d={}
    for m,c in p.items(): d[(m[0]+1,)+m[1:]]=c/(m[0]+1)
    return R.from_dict(d) if d else zero
def at(p,val):
    r=zero
    for m,c in p.items(): r+=R({(0,)+m[1:]:c*sp.QQ(val)**m[0]})
    return r
def refl(p): return p.compose(W,1-W)
def shift(p,k): # divide by w^k
    return R.from_dict({(m[0]-k,)+m[1:]:c for m,c in p.items()})
def Lf(g): # (6/w) int_0^w v(w-v) g dv
    out=[]
    for p in g:
        a=integ(W*p); b=integ(W*W*p); out.append(shift(6*(W*a-b),1) if p!=0 else zero)
    return out
L=Lf(g); U=[refl(p) for p in Lf([refl(p) for p in g])]
A=[at(6*integ(W*(1-W)*p),1) for p in g]
iA=inv(A)
def powr(a,k):
    r=[R(1)]+[zero]*O
    for _ in range(k): r=mul(r,a)
    return r
def sqrt1(a):
    r=[R(1)]+[zero]*O
    for i in range(1,O+1): r[i]=(a[i]-sum((r[j]*r[i-j] for j in range(1,i)),zero))/2
    return r
f0=[at(p,0) for p in f]; f1=[at(p,1) for p in f]
X=mul(sqrt1(A),mul(f0,f1)); out={'X':X}
Lp=[[R(1)]+[zero]*O]; Up=[[R(1)]+[zero]*O]
for _ in range(6): Lp.append(mul(Lp[-1],L)); Up.append(mul(Up[-1],U))
gw=[W*(1-W)*p for p in g]
for j,k in [(1,0),(2,0),(3,0),(4,0),(5,0),(6,0),(1,1),(2,1),(3,1),(2,2),(4,1),(5,1),(4,2),(3,2)]:
    P=mul(mul(gw,Lp[j]),Up[k]); val=[at(integ(p),1) for p in P]; n0=val[0]
    val=[p/n0.LC for p in val]; out[(j,k)]=mul(val,powr(iA,1+j+k))
    print(j,k,flush=True)
out['22']=mul(out[(1,0)],out[(1,0)]); out['23']=mul(out[(1,0)],out[(2,0)]);out['222']=mul(out['22'],out[(1,0)])
mon={'q2':(2,Q2),'q4':(4,Q4),'q2^2':(4,Q2**2),'q6':(6,Q6),'q2q4':(6,Q2*Q4),'q3^2':(6,Q3**2),'q2^3':(6,Q2**3)}
tab={str(k):[str(v[o].coeff(m)) for o,m in mon.values()] for k,v in out.items()}
import json
from sympy import Matrix,Rational as F
k=['(2, 0)','(3, 0)','(4, 0)','(5, 0)','(1, 1)','(2, 2)','(3, 2)']; s=Matrix([[F(x) for x in tab[q]] for q in k]).T.LUsolve(Matrix([F(x) for x in tab['X']]))
r={q[1:-1].replace(' ',''):str(v) for q,v in zip(k,s)}; r['0,0']=str(1-sum(s)); print(r)
json.dump({'note':'coefficients of X=1/R and of the tree means in q2,q4,q2^2,q6,q2q4,q3^2,q2^3, where 1/a = 1+q2 x^2+... about the middle of the ray; T6 = unique weights on these seven patterns matching all seven','cols':list(mon),'series':tab,'T6':r},open('series6.json','w'),indent=0)
