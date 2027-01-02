"""Hostile checks of the E_R : f_1 : F transfer (see REVIEW-TRANSFER.md). Exact unless marked."""
import itertools, random
from fractions import Fraction as Fr
import numpy as np, sympy as sp, mpmath as mp
random.seed(7); rng = np.random.default_rng(7)

# ---------- A. Soft graviton: brute-force solve, no eigenline argument ----------
# unknown: R0 (10x10), J (6x4), S0 (6).  q.R0.xi = c xi_i (S0_i + J_ia k_a), for all null q, q.xi=0.
g = np.diag([-1.]+[1.]*9)
def nullq():
    v = rng.normal(size=9)+1j*rng.normal(size=9)
    return np.concatenate([[np.sqrt((v*v).sum())], v])
def graviton_kernel(symmetric, tangent_only=False):
    pairs = [(a,b) for a in range(10) for b in range(a if symmetric else 0,10)]
    rows=[]
    for _ in range(40):
        q = nullq()
        if tangent_only:
            k = rng.normal(size=3)+1j*rng.normal(size=3); q = np.concatenate([[np.sqrt((k*k).sum())],k,np.zeros(6)])
        for _ in range(9):
            xi = rng.normal(size=10)+1j*rng.normal(size=10)
            xi[9 if not tangent_only else 1] -= (q@g@xi)/(q[9] if not tangent_only else q[1])
            r=[(q[a]*xi[b]+(q[b]*xi[a] if (symmetric and a!=b) else 0)) for a,b in pairs]
            r+= [-xi[4+i]*q[a] for i in range(6) for a in range(4)]
            rows.append(r)
    M=np.array(rows); _,s,vh=np.linalg.svd(M)
    N=vh[(s>1e-9*s[0]).sum():]
    return N.shape[0], np.linalg.matrix_rank(N[:,len(pairs):],tol=1e-8)
A = graviton_kernel(True)
assert A == (1,0)                      # only R0 ~ eta, and J=0
Ans = graviton_kernel(False)
assert Ans[1] == 24                    # without symmetry of R0 every J is allowed: symmetry is the whole content
At = graviton_kernel(True,True)
assert At[1] > 0                       # tangent rays alone do not kill J
A,Ans,At=[tuple(map(int,z)) for z in (A,Ans,At)]
print("A kernel (dim, rank J): symmetric",A,"| non-symmetric",Ans,"| tangent rays only",At)

# ---------- Grassmann engine, coefficients = truncated polynomials in the pole parameter e ----------
ORD=3
def pm(a,b):
    r=[Fr(0)]*ORD
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b[:ORD-i]): r[i+j]+=x*y
    return r
def sgn(a,b):
    s=0; a>>=1
    while a: s+=bin(a&b).count("1"); a>>=1
    return -1 if s&1 else 1
def gm(A,B):
    R={}
    for a,x in A.items():
        for b,y in B.items():
            if a&b: continue
            z=pm(x,y); s=sgn(a,b); t=R.setdefault(a|b,[Fr(0)]*ORD)
            for i in range(ORD): t[i]+=s*z[i]
    return R
def ga(*L):
    R={}
    for A in L:
        for a,x in A.items():
            t=R.setdefault(a,[Fr(0)]*ORD)
            for i in range(ORD): t[i]+=x[i]
    return R
def gs(c,A): return {a:pm(c,x) for a,x in A.items()}
def P(*c): return [Fr(x) for x in c]+[Fr(0)]*(ORD-len(c))
def skew(u):   # u = 12,13,14,23,24,34 entries (polys)
    N=[[P(0)]*4 for _ in range(4)]
    for (i,j),x in zip(itertools.combinations(range(4),2),u): N[i][j]=x; N[j][i]=[-y for y in x]
    return N
DUAL={(0,1):((2,3),1),(0,2):((1,3),-1),(0,3):((1,2),1),(1,2):((0,3),1),(1,3):((0,2),-1),(2,3):((0,1),1)}
def quad(N,H):
    return ga(*[gs([sg*y for y in N[c][d]],gm(H[a],H[b])) for (a,b),((c,d),sg) in DUAL.items()])
def padd(*L): return [sum(x) for x in zip(*L)]
def rand6(pf):  # random skew entries with Pfaffian = pf (poly): N12 N34 - N13 N24 + N14 N23
    r=[Fr(random.choice([-3,-2,-1,1,2,3])) for _ in range(5)]
    n12,n13,n14,n23,n24=r
    n34=[y/n12 for y in padd(pf,P(n13*n24-n14*n23))]
    return [P(n12),P(n13),P(n14),P(n23),P(n24),n34]
def polar(u,v): # mixed Pfaffian = 2 n1.n2
    f=lambda a,b: pm(a,b)
    return padd(f(u[0],v[5]),f(u[5],v[0]),[-x for x in f(u[1],v[4])],[-x for x in f(u[4],v[1])],f(u[2],v[3]),f(u[3],v[2]))

# ---------- B. B_{2,1}, grade ten, degree five: twelve numerators S=n1 P+n2 U, brute force poles ----------
def b21_rows(div):
    sr=Fr(random.choice([1,2,3])); s=sr*sr; y=Fr(random.choice([1,2,-1,3]))
    x = P(0,1) if div==1 else P(-s,1)            # X=xy, Y=(x+s)y; e -> 0 is the chosen divisor
    X=pm(x,P(y)); Y=pm(padd(x,P(s)),P(y))
    u1=rand6(X); u2=rand6(Y); N1=skew(u1); N2=skew(u2); Z=polar(u1,u2)
    xi=lambda l,A:{1<<(4*l+A):P(1)}
    q1=[ga(*[gs(N1[A][B],xi(0,B)) for B in range(4)]) for A in range(4)]
    q2=[ga(*[gs(N2[A][B],xi(1,B)) for B in range(4)]) for A in range(4)]
    th=[xi(2,A) for A in range(4)]
    # sqrt(y) absorbed in xi and theta; H' = x theta - sr q1, so numerator/(x^2 Y^2)
    Q=[ga(q1[A],q2[A],gs(P(sr),th[A])) for A in range(4)]
    H=[ga(gs(x,th[A]),gs(P(-sr),q1[A])) for A in range(4)]
    D=Q[0]
    for A in range(1,4): D=gm(D,Q[A])
    cols=[]
    mons=[pm(a,b) for a,b in itertools.combinations_with_replacement([X,Y,Z],2)]
    for N in (N1,N2):
        base=gm(D,quad(N,H)); cols+=[gs(m,base) for m in mons]
    keys=sorted(set().union(*cols))
    row=lambda o:[[c.get(k,P(0))[o] for c in cols] for k in keys]
    return row(0),row(1)
def rank(rows):
    rows=[r for r in rows if any(r)]; M=np.array([[float(x) for x in r] for r in rows])
    M/=np.abs(M).max(axis=1,keepdims=True); return int(np.linalg.matrix_rank(M,tol=1e-9)),M
dbl=[];smp=[]
for d in (1,2):
    for _ in range(4):
        a,b=b21_rows(d); dbl+=a; smp+=b
rd,_=rank(dbl); rs,_=rank(dbl+smp)
# soft rows: P(a,a,c)=0 and d/db P(a,a,c)=0, monomial order XX,XY,XZ,YY,YZ,ZZ
Xs,Ys,Zs=sp.symbols("X Y Z"); ms=[a*b for a,b in itertools.combinations_with_replacement([Xs,Ys,Zs],2)]
def soft(order):
    R=[]
    for (a,c) in [(1,0),(1,1),(1,-2),(2,5)]:
        v=[Fr(int(sp.diff(m,Ys,order).subs({Xs:a,Ys:a,Zs:c}))) for m in ms]
        R+= [v+[Fr(0)]*6,[Fr(0)]*6+v]
    return R
s0=soft(0); s1=soft(1)
n=lambda r:12-rank(r)[0]
out=dict(no_double_pole=12-rd,no_pole_at_all=12-rs,constant_soft=n(dbl+s0),both_soft=n(dbl+s0+s1),soft_without_pole_test=n(s0+s1))
print("B surviving numerators of 12:",out)
assert out==dict(no_double_pole=6,no_pole_at_all=0,constant_soft=2,both_soft=0,soft_without_pole_test=2)

# ---------- C. B_{1,3}, grade ten, degree seven ----------
S,T,U,t1,u1=sp.symbols("s t u t1 u1"); sm=[S*S,T*T,U*U,S*T,T*U,U*S]
def legs(c):  # soft leg i: the other pair's invariant stays fixed
    R=[]
    for hard,(a,b) in ((S,(T,U)),(T,(U,S)),(U,(S,T))):
        v=[sp.expand(m.subs({a:sp.Symbol("e")*t1,b:sp.Symbol("e")*u1},simultaneous=True)) for m in sm]
        e=sp.Symbol("e")
        R.append([x.coeff(e,0).subs(hard,1) for x in v])
        for w in (t1,u1): R.append([x.coeff(e,1).coeff(w).subs(hard,1) for x in v])
    return sp.Matrix(R)
L=legs(None); assert L.rank()==6      # no Bose symmetry needed: all six quadratics die
Lc=sp.Matrix([L.row(0),L.row(3),L.row(6)]); assert Lc.rank()==3   # constant test alone leaves st,tu,us
print("C quadratics surviving: constant only",6-Lc.rank(),", constant+linear",6-L.rank(),"; stu (next order) survives both")
# the one-open pole is really there: numerator order e^0 zero, order e^1 not, with Sigma!=0
def b13():
    y=Fr(1); lam=[(Fr(1),Fr(0)),(Fr(0),Fr(1)),(Fr(1),Fr(2))]; lt3=(Fr(3),Fr(5))
    # sum lam_i lt_i = -diag(e,1)
    l3=lam[2]
    lt=[[P(-l3[0]*lt3[0],-1),P(-l3[0]*lt3[1])],[P(-l3[1]*lt3[0]),P(-l3[1]*lt3[1]-1)],[P(lt3[0]),P(lt3[1])]]
    br=lambda i,j:padd(pm(lt[i][0],lt[j][1]),[-z for z in pm(lt[i][1],lt[j][0])])
    an=lambda i,j:lam[i][0]*lam[j][1]-lam[i][1]*lam[j][0]
    inv=[[an(i,j)*z for z in br(i,j)] for i,j in((0,1),(1,2),(2,0))]
    sm_=padd(*inv); assert sm_[0]==0 and sm_[1]!=0
    N=skew(rand6(P(0,1)))
    v=lambda l,A:{1<<(4*l+A):P(1)}
    Q=[ga(*[gs(N[A][B],v(0,B)) for B in range(4)],*[gs(P(lam[i][0]),v(1+i,A)) for i in range(3)]) for A in range(4)]
    M=[ga(gs(br(1,2),v(1,A)),gs(br(2,0),v(2,A)),gs(br(0,1),v(3,A))) for A in range(4)]
    # psi^4 component of Q_-: psi = -(lam^- theta) is removed by extracting the top of psi
    D=Q[0]
    for A in range(1,4): D=gm(D,Q[A])
    R=gm(D,quad(N,M))
    Sig=sum(z[0]**2 for z in inv)
    return R,Sig
R,Sig=b13()
z0=any(r[0] for r in R.values()); z1=any(r[1] for r in R.values())
print("C psi-top projection: double pole",z0,", simple pole",z1,", Sigma at pole",Sig)
assert Sig!=0 and z1

# ---------- D. D(-1) leaving the brane: tail degree against the EFT count ----------
# integrand R^5 dR int du u^(11+2o) exp(-a u^4-R^2u^2) (SWY (3.9) has u^19 for o=4).
for o,b in((0,2),(2,1),(4,0)):
    p=11+2*o; f=lambda R: R**5*mp.quad(lambda u:u**p*mp.exp(-u**4-R*R*u*u),[0,1/R,4/R,20/R])
    slope=mp.log(f(200)/f(100))/mp.log(2); tail=-(slope+1)
    first=(4+(o if o<4 else 4))+round(float(tail))     # leading degree of B + tail power
    lines={0:2,2:3,4:4}[o]; eft=o+4*(lines-1)+6         # bulk R^4 (e=6) with `lines` ends on the brane
    print(f"D B_({b},{o}): tail R^-{float(tail):.3f}, first non-analytic degree {first}, EFT R^4 count {eft}, needed degree {o+4}")
    assert first==eft>o+4

# ---------- E. Independent leading-order numbers at charge one ----------
y=sp.symbols("y",positive=True); z2=sp.pi**2/6
rF=4*sp.pi**4/(2*sp.pi**5*y/3); rf=sp.pi/(z2*y); rR=1/(sp.pi*y/6)
assert sp.simplify(rF-rf)==0==sp.simplify(rf-rR)
print("E charge-one/disk: F (SWY 3.16), f1 (LSWY 3.11), E_R (BBG) all =",sp.simplify(rF))

# ---------- F. Charge two ----------
q=sp.symbols("q"); pk=[1,1,2,3,5,7,11]; sig=lambda k:sum(Fr(1,d) for d in range(1,k+1) if k%d==0)
ser=sp.series(sp.log(sum(p*q**k for k,p in enumerate(pk))),q,0,7).removeO()
assert all(ser.coeff(q,k)==sp.Rational(sig(k).numerator,sig(k).denominator) for k in range(1,7))
mp.mp.dps=25
PT=[1]+[0]*60
for n_ in range(1,61):
    for m_ in range(n_,61): PT[m_]+=PT[m_-n_]
def defect(a):    # best c for A y + c log y + 2 sum a_k e^{-2 pi k y}, f(y)=f(1/y): fit at y=1.2, test at 1.6
    h=lambda Y: mp.pi/6*(Y-1/Y)+2*mp.nsum(lambda k:a(int(k))*(mp.e**(-2*mp.pi*k*Y)-mp.e**(-2*mp.pi*k/Y)),[1,60])
    c=-h(mp.mpf("1.2"))/(2*mp.log(mp.mpf("1.2"))); return c,h(mp.mpf("1.6"))+2*c*mp.log(mp.mpf("1.6"))
g1=defect(lambda k:mp.mpf(sig(k).numerator)/sig(k).denominator); g2=defect(lambda k:mp.mpf(PT[k])/k)
print("F inversion defect, harmonic modes: divisor",mp.nstr(g1,8)," p(k)/k",mp.nstr(g2,8))
assert abs(g1[1])<1e-10 and abs(g1[0]+.5)<1e-10 and abs(g2[1])>1e-4
print("all checks passed")
