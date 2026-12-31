"""Covariant-lattice vertex algebra for D(-1)/D3 strings.
Charge vector L=(h1,h2 | h3,h4,h5 ; q ; y).  Metric: +h.h' - q q' + y y'.
h=weights of SO(4)xSO(6), q=phi charge, y=+-1/sqrt2 stands for a (weight-1/4) twist field
pair with <Delta Deltabar>=|z|^{-1/2}.  y is stored in units of 1/sqrt2.
y is only a bookkeeping device: exact for correlators with <=2 twist fields.
V_L V_L' ~ eps(L,L') |z|^{L.L'} V_{L+L'},  eps bimultiplicative, built on a lattice basis e_i:
eps(e_i,e_j)=exp(i pi (e_i.e_j + p_i p_j)) for i>j, 1 otherwise."""
import itertools, numpy as np
from fractions import Fraction as F
H=F(1,2)
def dot(a,b): return sum(x*y for x,y in zip(a[:5],b[:5]))-a[5]*b[5]+H*a[6]*b[6]
def add(*v): return tuple(sum(c) for c in zip(*v))
def neg(v): return tuple(-c for c in v)
def par(L): return int(2*L[5])%2          # R (q half-integer) is odd
# --- GSO: S^{alphadot}: weights (+-)/2 ; S_alpha: (++),(--).  6D: '4' = A label of Theta_A
A6={4:(H,H,H),1:(H,-H,-H),2:(-H,H,-H),3:(-H,-H,H)}       # weights carried by Theta_A   (mu, theta ops)
U6={k:tuple(-x for x in v) for k,v in A6.items()}        # weights carried by Theta^A   (lambda ops)
dotw={1:(H,-H),2:(-H,H)}                                 # S^{alphadot} op weights
undw={1:(H,H),2:(-H,-H)}                                 # S_alpha op weights
Z2=(F(0),F(0)); Z3=(F(0),)*3; O=F(0)
def Vlam(ad,A): return dotw[ad]+U6[A]+(-H,O)             # lambda_{ad A} S^{ad} Theta^A
def Vth(al,A): return undw[al]+A6[A]+(-H,O)              # theta^{al A} S_al Theta_A
def Vw(ad,s): return dotw[ad]+Z3+(F(-1),F(s))
def Vmu(A,s): return Z2+A6[A]+(-H,F(s))
def Vpsi(i,s): 
    v=[O]*7; v[i]=F(s); v[5]=F(-1); return tuple(v)
def basis():
    c=[Vlam(1,1),Vth(1,4),Vw(1,1)]+[Vpsi(i,s) for i in range(5) for s in(1,-1)]+[Vlam(a,A) for a in(1,2) for A in(1,2,3,4)]
    c+=[Vth(a,A) for a in(1,2) for A in (1,2,3,4)]
    # basis = 6 vectors generating the D(-1)-D(-1) lattice, then w LAST (its row w.e_i may be half-integral
    # against theta; bilinearity keeps every *integral* pair with the right statistics)
    dd=c[:2]+c[3:]; allv=dd+[Vw(a,s) for a in(1,2) for s in(1,-1)]+[Vmu(A,s) for A in A6 for s in(1,-1)]
    import random
    rng=random.Random(1)
    while True:
        b=rng.sample(dd,6)+[Vw(1,1)]
        M=np.array([[float(x) for x in v] for v in b])
        if abs(np.linalg.det(M))<1e-9: continue
        Mi=np.linalg.inv(M)
        X=np.array([[float(x) for x in v] for v in allv])@Mi
        if np.allclose(X,np.round(X)): return b,Mi
class Alg:
    def __init__(s,seed=None):
        s.b,s.Mi=basis()
        n=7; s.E=np.zeros((n,n))
        for i in range(n):
            for j in range(i):
                s.E[i,j]=float(dot(s.b[i],s.b[j])+par(s.b[i])*par(s.b[j]))
        if seed is not None:   # random change of cocycle by symmetric form (coboundary) -> only rephases V's
            r=np.random.default_rng(seed); K=r.random((n,n)); s.E=s.E+K+K.T
        for v in s.b: assert (dot(v,v)-par(v))%2==0
    def co(s,L): return np.array([float(x) for x in L])@s.Mi
    def eps(s,a,b): return np.exp(1j*np.pi*(s.co(a)@s.E@s.co(b)))
    def corr(s,*V):
        """structure coefficient of ordered correlator (multiplying prod |z_ij|^{Li.Lj}); 0 if charge not saturated"""
        t=add(*V)
        if t!=(0,0,0,0,0,-2,0): return 0
        r=1
        for i in range(len(V)):
            for j in range(i+1,len(V)): r=r*s.eps(V[i],V[j])
        return r
if __name__=="__main__":
    A=Alg(); print("basis",[tuple(map(str,v)) for v in A.b])
    DD=[Vlam(a,B) for a in(1,2) for B in A6]+[Vth(a,B) for a in(1,2) for B in A6]+[Vpsi(i,s) for i in range(5) for s in(1,-1)]
    LOC=[Vlam(a,B) for a in(1,2) for B in A6]+[Vpsi(i,s) for i in range(2,5) for s in(1,-1)]+[Vw(a,s) for a in(1,2) for s in(1,-1)]+[Vmu(B,s) for B in A6 for s in(1,-1)]
    for nm,S in(("DD (incl theta)",DD),("local set incl. twists, no theta/a",LOC)):
        bad=0;nonint=0
        for a in S:
            for b in S:
                d=dot(a,b)
                if d.denominator!=1: nonint+=1; continue
                x=A.eps(a,b)*(-1)**int(d); y=A.eps(b,a)*(-1)**(par(a)*par(b))
                bad+=abs(x-y)>1e-9
        print(nm,"non-integral pairs",nonint,"statistics violations",bad)
    # cyclicity of all 3- and 4-pt functions with composable boundary conditions
    allv=set(DD+LOC); 
    def ok(seq):
        # y-pattern must alternate cyclically: after a y=+1 operator we sit on D3, only y=-1 allowed next
        ys=[v[6] for v in seq]
        st=None
        n=len(ys); tw=[(i,y) for i,y in enumerate(ys) if y!=0]
        if not tw: return True
        for (i,y),(j,y2) in zip(tw,tw[1:]+tw[:1]):
            if y2!=-y: return False
        # DD operators must not sit on the D3 segment (between y=+1 and next y=-1)
        for (i,y) in tw:
            if y==1 and ys[(i+1)%n]!=-1: return False
        return True
    n3=v3=0
    L=list(allv)
    for t in itertools.product(L,repeat=3):
        if add(*t)!=(0,0,0,0,0,-2,0) or not ok(t): continue
        n3+=1; a=A.corr(*t); b=A.corr(t[2],t[0],t[1])*(-1)**par(t[2]); v3+=abs(a-b)>1e-9
    print("3-pt cyclicity: tested",n3,"violations",v3)
    Rr=[v for v in L if par(v)]
    n4=v4=0
    import collections
    byc=collections.defaultdict(list)
    for a in Rr:
        for b in Rr: byc[add(a,b)].append((a,b))
    for c,l in byc.items():
        for d in byc.get(add((0,0,0,0,0,-2,0),neg(c)),[]):
            for p in l:
                t=p+d
                if not ok(t): continue
                n4+=1; a=A.corr(*t); b=A.corr(t[3],*t[:3])*(-1); v4+=abs(a-b)>1e-9
    print("4-fermion cyclicity: tested",n4,"violations",v4)
