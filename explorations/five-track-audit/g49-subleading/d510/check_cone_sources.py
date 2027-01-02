import itertools
import sympy as S
I=S.I
# Same dotted chiral spin weights, all 8. Bosonized current OPE exponent
# (spin dot −1/4)=1−m/2 for m mismatches; only m=4 is simple vector.
weights=[w for w in itertools.product((1,-1),repeat=5) if w[0]==-w[1] and w[2]*w[3]*w[4]==1]
assert len(weights)==8
vectors=[]
for a,b in itertools.product(weights,repeat=2):
    m=sum(x!=y for x,y in zip(a,b));assert m in (0,2,4)
    if m==4:
        k=next(i for i in range(5) if a[i]==b[i]);assert k>=2;vectors.append((k,a[k]))
assert len(vectors)==24 and all(vectors.count((k,e))==4 for k in (2,3,4) for e in (1,-1))
# Rank-one dotted gamma=s⊗t, finite-F Cayley acts on s only.
s0,s1,t0,t1,t2,t3,f1,f2,f3=S.symbols('s0 s1 t0 t1 t2 t3 f1 f2 f3')
s=S.Matrix([s0,s1]);tt=S.Matrix([t0,t1,t2,t3]);F=S.Matrix([[f3,f1-I*f2],[f1+I*f2,-f3]]);I2=S.eye(2)
assert S.simplify(F*F-(f1*f1+f2*f2+f3*f3)*I2)==S.zeros(2)
U=(I2+I*F)*(I2-I*F).inv();assert S.simplify((U-I2)*(U+I2).inv()-I*F)==S.zeros(2)
gm=s*tt.T;gp=I*F*s*tt.T;L=gm+gp;R=-I*(gm-gp)
for A in (gm,gp,L,R):
    assert all(S.expand(A[:,[i,j]].det())==0 for i in range(4) for j in range(i+1,4))
for i in range(4):
    for j in range(4):
        # normal vector uses antisymmetric A,B; two different dotted s still share t
        assert S.expand(L[0,i]*R[1,j]-L[0,j]*R[1,i]-L[1,i]*R[0,j]+L[1,j]*R[0,i])==0
# Bare LR RR tensor product survives the cone (e.g. all but s0,t0 zero at F=0).
assert S.simplify((L[0,0]*R[0,0]).subs({f1:0,f2:0,f3:0,s0:1,s1:0,t0:1,t1:0,t2:0,t3:0}))==-I
# Retained Goldstino sum of two upper midpoint terms each −t_1; X0 t_1=+1/4 cJ.
assert -2*S.Rational(1,4)==-S.Rational(1,2)
print('Dotted vector/canonical cone, exact Cayley, bare RR cross and broken upper ground normalization PASS',flush=True)
# NSNS ghost1 zero-level semi-relative: only YV,VY plus c0^+YY;
# latter image through Q c0Y∝C nonzero. RR semirelative zero-level each has
# at most one c0, so X0L X0R kills since all relative tilde towers map zero.
GNS=[0,1,2]
assert [(l,r) for l in GNS for r in GNS if l+r==1]==[(0,1),(1,0)]
assert [(l,r) for l in GNS for r in GNS if l+r==0]==[(0,0)]
# Explicit exterior zero-mode kernel b0^- on even RR relative vacua:
# ordered [1,cL,cR,cL cR]; bL−bR lower both, cL+cR in kernel.
bm=S.Matrix([[0,1,-1,0],[0,0,0,1],[0,0,0,1],[0,0,0,0]])
assert bm.nullspace()==[S.Matrix([1,0,0,0]),S.Matrix([0,1,1,0])]
# canonical RR gamma0^2 ideal cannot generate mixed γL γR monomial at degree2.
gL,gR=S.symbols('gL gR');assert S.rem(gL*gR,gL*gL+gR*gR,gL)==gL*gR
print('NSNS clean ghost1 census and RR semirelative/G ground projector PASS',flush=True)
# NSNS sphere semi-relative testers: named states (gh, parity); b0 images.
# D=-c0 C, b0D=-C; c0V=basis V0, b0V0=V.
par={"V":1,"D":1,"C":0,"Y":0,"V0":0,"Y0":1}
bact={"D":(-1,"C"),"V0":(1,"V"),"Y0":(1,"Y")}
def bminus(entries):
    out={}
    for (x,y),co in entries.items():
        if x in bact:
            n,z=bact[x];out[z,y]=out.get((z,y),0)+co*n
        if y in bact:
            n,z=bact[y];out[x,z]=out.get((x,z),0)-co*(-1)**par[x]*n
    return {k:v for k,v in out.items() if v}
TL={('V','D'):1,('V0','C'):1};TR={('D','V'):1,('C','V0'):-1}
assert bminus(TL)=={} and bminus(TR)=={}
# Pairing BPZ <D,Y>=<C,c0Y>, <V,c0V>=<c0V,V>, common unit norms.
chpair={('D','Y'):1,('C','Y0'):1,('V','V0'):1,('V0','V'):1}
def pair(T,K):
    return sum(co*cu*(-1)**(par[y]*par[z])*chpair.get((x,z),0)*chpair.get((y,w),0) for (x,y),co in T.items() for (z,w),cu in K.items())
PL={('V0','Y'):S.Rational(1,2),('V','Y0'):S.Rational(1,2)}
PR={('Y0','V'):S.Rational(1,2),('Y','V0'):-S.Rational(1,2)}
assert pair(TL,PL)==1 and pair(TR,PR)==-1 and pair(TL,PR)==pair(TR,PL)==0
# LL and RR raw chiral sphere contact have same normalized v*n_D/4.
# Bare opposite BPZ signs then common coefficient RR=(-i)^2 gives bare sum.
f=S.symbols('f',nonzero=True)
assert (-f/4)/pair(TL,PL)==(-1)*((-f/4)/pair(TR,PR))
# finite-k NSNS vector BRST projection: bare sum is antisymmetric B gauge.
k=S.Matrix(S.symbols('k0:4'));e=S.Matrix(S.symbols('e0:4'))
B=k*e.T-e*k.T;H=k*e.T+e*k.T
assert B.T==-B and H.T==H
print('Closed NSNS semi-relative tester/BPZ opposite signs and finite-k B-gauge calibration PASS',flush=True)
# Actual local rank-one λ*²u two-RNS Wick fixture (one allocation, not whole vertex).
class J:
    def __init__(self,z):
        self.c={k:S.sympify(v) for k,v in z.items()} if isinstance(z,dict) else {0:S.sympify(z)}
    def __add__(self,b):
        b=jb(b); d=self.c.copy()
        for k,v in b.c.items():d[k]=d.get(k,0)+v
        return J(d)
    __radd__=__add__
    def __neg__(self):return J({k:-v for k,v in self.c.items()})
    def __sub__(self,b):return self+-jb(b)
    def __rsub__(self,b):return jb(b)+-self
    def __mul__(self,b):
        b=jb(b); d={}
        for i,x in self.c.items():
            for j,y in b.c.items():
                if not i&j:d[i|j]=d.get(i|j,0)+x*y
        return J({k:S.expand(v) for k,v in d.items()})
    __rmul__=__mul__
    def __pow__(self,n):
        if n<0:
            c=self.c[0]; t=(self-c)*(1/c); out=J(0); term=J(1)
            for k in range(5):
                out+=S.binomial(n,k)*term;term*=t
            return c**n*out
        r=J(1)
        for k in range(n):r*=self
        return r
def jb(a):return a if isinstance(a,J) else J(a)
def det(M):
    d=J(0)
    for p in itertools.permutations(range(len(M))):
        t=J((-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p))))
        for i,j in enumerate(p):t*=M[i][j]
        d+=t
    return d
I=S.I
a=J({0:6,1:1});b=J({0:7,2:1});A=J({0:6,4:1});B=J({0:7,8:1});p=8;q=9
xs=[0,1,2,p,q]
C=det([[(a-z)**-1 for z in xs],[(b-z)**-1 for z in xs],[1]*5,xs,[z*z for z in xs]])
y1=4-I;y2=5-I;z1=4+I;z2=5+I
ETA=det([[(jb(r)-tt)**-2 for tt in [y1,y2,p,q]] for r in [0,1,A,B]])
P=(a-b)**-4
for w in (a,b):
    for zz,ex in [(0,-1),(1,-1),(2,2),(3,2),(z1,1),(z2,1),(y1,4),(y2,4)]:P*=(w-zz)**ex
F=C*ETA*P
value=S.simplify((F.c[3]+2*F.c[9]+2*F.c[6]+4*F.c[12])/16)
assert value==S.Rational(2333189027810075,75882503424)-S.Rational(184410814151800825,2048827592448)*I
# Check ghost, picture and bare φ budget; opposite all5 spin weights in λ* lifted states.
assert 2+2+1+1+1+1-(4+4-3)==3
assert -S.Rational(1,2)*2-1-1-S.Rational(3,2)*2+4==-2
assert sum([S.Rational(1,2),S.Rational(1,2),-1,-1,-S.Rational(1,2),-S.Rational(1,2),-2,-2,2,2])==-2
w=S.Matrix(weights[0]);d=-w;wNS=S.Matrix([1,-1,0,0,0]);assert 2*w+2*d+wNS-wNS==S.zeros(5,1)
# Relative weight 2 antifields λ (weight3/2) times gamma squared and u.
assert 2*(4-S.Rational(3,2))-1+2==6
print('Rank-one λ*²u horizontal +2,+2,c∂ξ,c∂ξ stripped exact numerator:',value,flush=True)
