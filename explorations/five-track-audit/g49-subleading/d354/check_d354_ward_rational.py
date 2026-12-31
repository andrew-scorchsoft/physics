"""D354/D355: exact characteristic-zero certificate for the D353 regular second-order Ward test.

Independent rational rank certificate built on the D353 enumerated monomials/Grassmann tensors.
The coefficient matrix is evaluated at 12 nonsingular integer displacement/realified flux points.
Rephase J3=iK and the columns by i^(number of J3 derivatives - exponent of J3).
Clear each row by 2^16 h^12; recover all signed integer coefficients in Z/(2^512+1)
with i=2^256. This modulus need not be prime; all denominators are inverted by gcd.
The analytic magnitude bound <2^250 follows from the small coordinates, polynomial weights,
the displayed h powers, and finite 8-generator exterior algebra (see WARD-RATIONAL.md).
A small prime is only used to pick a candidate nonsingular minor. The proof is a checked rational
left functional on ALL 3369 nuisance columns and the five targets, not a modular rank inference.
Requires NumPy, SymPy and python-flint. No files written; default 12 points.
"""
try: import flint
except ImportError: raise SystemExit("needs: pip install python-flint")
import numpy as np, itertools, random
p=2**512+1
I=2**256
assert I*I%p==p-1
def inv(a): return pow(int(a)%p,-1,p)
half=inv(2)
def msign(a,b):
    if a&b: return 0
    s=0; a>>=1
    while a: s+=bin(a&b).count('1'); a>>=1
    return -1 if s&1 else 1
SG=np.array([[msign(a,b) for b in range(256)] for a in range(256)],dtype=object)
IDX=np.arange(256)
def zero(): return np.zeros(256,dtype=object)
def one(c=1):
    z=zero(); z[0]=c%p; return z
def gen(i):
    z=zero(); z[1<<i]=1; return z
def mul(a,b):
    r=zero()
    for m in np.nonzero(a)[0]:
        ok=SG[m]!=0
        r[IDX[ok]|m]=(r[IDX[ok]|m]+(SG[m][ok]*b[ok]%p)*a[m])%p
    return r
def dl(i,a): # left derivative
    r=zero()
    for m in np.nonzero(a)[0]:
        if m>>i&1:
            s=bin(m&((1<<i)-1)).count('1')
            r[m^(1<<i)]=(a[m]*(-1 if s&1 else 1))%p
    return r
PAIRS=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
PF={0:(5,1),1:(4,-1),2:(3,1),3:(2,1),4:(1,-1),5:(0,1)}  # dual partner, sign in Pfaffian
def pf(z): return (z[0]*z[5]-z[1]*z[4]+z[2]*z[3])%p
lam=[gen(i) for i in range(8)]
# bilinears: P=x z x, Q=y z y, W=x z y ; coefficient tensors per z_a
def bil(al,be,a):
    A,B=PAIRS[a]
    t=mul(lam[4*al+A],lam[4*be+B]); u=mul(lam[4*al+B],lam[4*be+A])
    return (t-u)%p
Pc=[bil(0,0,a) for a in range(6)]; Qc=[bil(1,1,a) for a in range(6)]; Wc=[bil(0,1,a) for a in range(6)]
q4=inv(4)
# lower-index vectors: Z^c = sum_a z_a Lo[c][a]
Lo=[[ (Pc[a]+Qc[a])*q4%p for a in range(6)],
    [ (Pc[a]-Qc[a])%p*q4%p*I%p for a in range(6)],
    [ Wc[a]*half%p*I%p for a in range(6)]]
# coords: 0-5 z_a ; 6,7,8 = Jp,Jm,J3 ; 9-16 lambda
# J^2 = Jp Jm + J3^2 ; J.Z = (Jp P + Jm Q)/4 + J3 Z3 ; Z^2 = P Q/4 + Z3^2
Pj=[Pc,Qc,[I*half%p*2*v%p for v in Wc]]  # so J.Z = 1/4(Jp P+Jm Q) + J3 W3/... (see T)
Tj=[[q4*v%p for v in Pc],[q4*v%p for v in Qc],Lo[2]]   # J.Z = sum_j J_j z_a Tj[j][a]
def lc(cs,vs):
    r=zero()
    for c,v in zip(cs,vs):
        c=int(c)%p
        if c: r=(r+c*v)%p
    return r
# Z^2 as tensor: z_a z_b S_ab , S_ab = 4 T0a T1b (sym) + T2a T2b
S=[[None]*6 for _ in range(6)]
for a in range(6):
    for b in range(6):
        S[a][b]=(2*(mul(Tj[0][a],Tj[1][b])+mul(Tj[0][b],Tj[1][a]))+mul(Tj[2][a],Tj[2][b]))%p
class Pt:
    def __init__(s_,z,J,s):
        s_.z=z;s_.J=J;s_.s=s
        h=s*pf(z)%p; s_.h=h; hi=inv(h); s_.hi=hi
        hd=[s*PF[a][1]*z[PF[a][0]]%p for a in range(6)]; s_.hd=hd
        hdd=[[ (s*PF[a][1] if PF[a][0]==b else 0) for b in range(6)] for a in range(6)]
        J2=(J[0]*J[1]+J[2]*J[2])%p; s_.J2=J2
        J2d=[J[1],J[0],2*J[2]%p]; J2dd=[[0,1,0],[1,0,0],[0,0,2]]
        # vectors (lambda-valued)
        Va=[lc(J,[Tj[j][a] for j in range(3)]) for a in range(6)]   # d_a (J.Z)
        Zj=[lc(z,Tj[j]) for j in range(3)]                          # d_j (J.Z)
        JZ=lc(z,Va); s_.JZ=JZ; s_.Zj=Zj
        Sa=[lc(z,S[a]) for a in range(6)]; ZZ=lc(z,Sa); s_.ZZ=ZZ
        e2,e3,e4,e5,e6=[pow(hi,k,p) for k in (2,3,4,5,6)]
        s_.w=(one(J2*e2)+2*e3*JZ+e4*ZZ)%p
        # function f_n=h^-n derivs
        def fd(n,a): return -n*pow(hi,n+1,p)%p*hd[a]%p
        def fdd(n,a,b): return (n*(n+1)%p*pow(hi,n+2,p)%p*(hd[a]*hd[b]%p)-n*pow(hi,n+1,p)*hdd[a][b])%p
        D1=[None]*17; D2=[[None]*17 for _ in range(17)]
        for a in range(6):
            D1[a]=(one(J2*fd(2,a))+2*fd(3,a)%p*JZ%p+2*e3%p*Va[a]%p+fd(4,a)*ZZ%p+2*e4%p*Sa[a]%p)%p   # reduce each term: int64
            for b in range(6):
                D2[a][b]=(one(J2*fdd(2,a,b))+2*fdd(3,a,b)%p*JZ%p+2*fd(3,a)%p*Va[b]%p+2*fd(3,b)%p*Va[a]%p
                   +fdd(4,a,b)*ZZ%p+2*fd(4,a)%p*Sa[b]%p+2*fd(4,b)%p*Sa[a]%p+2*e4%p*S[a][b])%p
            for j in range(3):
                D2[a][6+j]=D2[6+j][a]=(one(J2d[j]*fd(2,a))+2*fd(3,a)%p*Zj[j]%p+2*e3*Tj[j][a])%p
        for j in range(3):
            D1[6+j]=(one(J2d[j]*e2)+2*e3*Zj[j])%p
            for k in range(3): D2[6+j][6+k]=one(J2dd[j][k]*e2)
        for i in range(8):
            D1[9+i]=dl(i,s_.w)
            for a in range(9): D2[a][9+i]=D2[9+i][a]=dl(i,D1[a])
        for i in range(8):
            for k in range(8): D2[9+i][9+k]=dl(i,D1[9+k])
        s_.D1=D1;s_.D2=D2
# symmetric matrix s_{al be}: J.Z = 1/2 s lam z lam ; s=[[Jp/2, iJ3/2],[iJ3/2,Jm/2]]
def Dop(pt,al,A):
    """components (17) of covariant D_{al,A} = 4 adj(s)_{al be} d_{be,A} + 1/2 (Sigma lam_al)_A . d_chi (index raised)"""
    J=pt.J; adj=[[J[1]*half%p,-I*J[2]*half%p],[-I*J[2]*half%p,J[0]*half%p]]
    comp=[zero() for _ in range(17)]
    for be in range(2): comp[9+4*be+A]=one(4*adj[al][be])
    # (z lam_al)_A = sum_B z_AB lam_al,B ; lower vector component a=(A,B): +-lam
    low=[zero() for _ in range(6)]
    for a,(P_,Q_) in enumerate(PAIRS):
        if P_==A: low[a]=lam[4*al+Q_]
        elif Q_==A: low[a]=(-lam[4*al+P_])%p
    for a in range(6):
        b,sg=PF[a]; comp[a]=(half*2*pt.s*sg*low[b])%p
    return comp
def act(comp,D1):
    r=zero()
    for c,d in zip(comp,D1):
        if d is not None: r=(r+mul(c,d))%p
    return r
# enumerate regular (polynomial in z,J,lambda) coefficients at correct weight & torus weight
def nf(f): return tuple(x-f[3] for x in f[:3])
def vadd(*v): return tuple(map(sum,zip(*v)))
def wtz(a): f=[0]*4; f[PAIRS[a][0]]-=1; f[PAIRS[a][1]]-=1; return nf(f)+(0,)
def wtl(i): f=[0]*4; f[i%4]=1; return nf(f)+((1 if i<4 else -1),)
WJ=[(0,0,0,-2),(0,0,0,2),(0,0,0,0)]
CW=[wtz(a) for a in range(6)]+WJ+[wtl(i) for i in range(8)]
CS=[2]*6+[4]*3+[3]*8     # twice scaling weights
neg=lambda v: tuple(-x for x in v)
f0=[0]*4; f0[0]=-1
TARGET=nf(f0)+(1,)       # weight of D_{x,0}
Zm={d:[m for m in itertools.product(range(d+1),repeat=6) if sum(m)==d] for d in range(12)}
def zw(m): return vadd((0,0,0,0),*[tuple(k*x for x in CW[a]) for a,k in enumerate(m)])
def monos(sc2,wt,axis):
    """list (S,zm,Jm) with 2*scale = sc2, torus wt"""
    out=[]
    for S in range(256):
        a=bin(S).count('1'); r=sc2-3*a
        if r<0: continue
        wS=vadd((0,0,0,0),*[CW[9+i] for i in range(8) if S>>i&1])
        if r%2: continue
        for n in range(r//4+1):
            d=(r-4*n)//2
            for jm in itertools.product(range(n+1),repeat=3):
                if sum(jm)!=n: continue
                if axis and (jm[0] or jm[1]): continue
                wJ=(0,0,0,2*(jm[1]-jm[0]))
                need=vadd(wt,neg(wS),neg(wJ))
                for zm in ZW[d].get(need,()): out.append((S,zm,jm))
    return out
ZW={}
for d in range(12):
    ZW[d]={}
    for m in Zm[d]: ZW[d].setdefault(zw(m),[]).append(m)
SH=0
def first(axis,transJ=True):
    L=[]
    for c in range(17):
        if axis and c in(6,7) and not transJ: continue
        for m in monos(SH+5+CS[c],vadd(TARGET,CW[c]),axis): L.append((c,None,m))
    return L
def second(axis,transJ=True):
    L=[]
    for a in range(17):
        for b in range(a,17):
            if a==b and a>=9: continue
            if axis and not transJ and (a in(6,7) or b in (6,7)): continue
            for m in monos(SH+5+CS[a]+CS[b],vadd(TARGET,CW[a],CW[b]),axis): L.append((a,b,m))
    return L
import time
SH=kh=0; axis,tr,order,Np=0,1,'2',12
random.seed(11); rnd=lambda: random.randrange(1,5)
s=1; t0=time.time()
F=first(axis,tr); G=second(axis,tr) if order[0]=='2' else []
oddm=np.array([m for m in range(256) if bin(m).count('1')&1])
def rmulL(S,b):
    r=zero(); ok=SG[S]!=0
    r[IDX[ok]|S]=(SG[S][ok]*b[ok])%p
    return r
def targets(pt,D):
    """(1-w)^2 * D applied to C1 pieces; Dw=0. returns q, P1,P2,P3 and extra Z3^2/h^3 piece"""
    hi=pt.hi; hp=lambda n: pow(hi,n,p); J=pt.J; z0=zero()
    def DF(X,dX,n):
        r=zero(); X_=hp(n)*X%p
        for a in range(6): r=(r+mul(D[a],(hp(n)*dX[a]-n*hp(n+1)%p*pt.hd[a]%p*X)%p))%p
        for i in range(8): r=(r+mul(D[9+i],dl(i,X_)))%p
        return r
    om=(one()-pt.w)%p; om2=mul(om,om)
    A=act(D[:6],[one(x) for x in pt.hd])
    dJZ=[lc(J,[Tj[j][a] for j in range(3)]) for a in range(6)]
    dZZ=[2*lc(pt.z,S[a])%p for a in range(6)]
    Z3=pt.Zj[2]
    T=[mul(om2,A)]
    for X,dX,n in ((one(pt.J2),[z0]*6,1),(pt.JZ,dJZ,2),(pt.ZZ,dZZ,3),(mul(Z3,Z3),[2*mul(Z3,Tj[2][a])%p for a in range(6)],3)):
        T.append(-2*mul(om,DF(X,dX,n))%p)
    return T
rows=[]
for k in range(Np):
    J=[rnd(),rnd(),I*rnd()%p]
    z=[rnd() for _ in range(6)]
    while not pf(z): z=[rnd() for _ in range(6)]
    assert abs(z[0]*z[5]-z[1]*z[4]+z[2]*z[3])<=48
    pt=Pt(z,J,s); D=Dop(pt,0,0)
    assert not act(D,pt.D1).any(), 'D_i w must vanish'
    om=(one()-pt.w)%p
    pz=[[pow(x,e,p) for e in range(14)] for x in pt.z]; pJ=[[pow(x,e,p) for e in range(14)] for x in J]
    def val(m):
        v=pow(pt.hi,kh,p)
        for a,e in enumerate(m[1]): v=v*pz[a][e]%p
        for a,e in enumerate(m[2]): v=v*pJ[a][e]%p
        return v
    base={}
    blk=[]
    for a,_,m in F:
        if a not in base: base[a]=mul(om,pt.D1[a])
        blk.append(rmulL(m[0],base[a])*val(m)%p*pow(I, ((a==8)-m[2][2])%4,p)%p)
    for a,b,m in G:
        if (a,b) not in base:
            dd=mul(om,pt.D2[a][b]); d1=mul(pt.D1[a],pt.D1[b])
            base[a,b]={'2':(dd+2*d1)%p,'2a':(dd+d1)%p,'2b':d1,'2c':dd,'2d':(dd+3*d1)%p,'2e':(dd+half*d1)%p}[order]
        blk.append(rmulL(m[0],base[a,b])*val(m)%p*pow(I, ((a==8)+(b==8)-m[2][2])%4,p)%p)
    blk+=targets(pt,D)
    scale=2**16*pow(int(pt.h),12,p)%p
    arr=np.array(blk,dtype=object).T[oddm]*scale%p
    arr=np.where(arr>p//2,arr-p,arr)
    assert max(abs(int(x)) for x in arr.flat)<2**250, "non-real or denominator not cleared"
    rows.append(arr)
M=np.concatenate(rows); M=M[(M!=0).any(axis=1)]
print('matrix',M.shape,'max bits',max(abs(int(x)).bit_length() for x in M.flat),flush=True)


p=2147483629
while p%4!=1: p-=2
# 2147483629 is prime and 1 mod 4? use exact sympy test
import sympy
while not sympy.isprime(p): p-=4
nu=M.shape[1]-5
N=M[:,list(range(nu))+[nu+1,nu+4]]
md=flint.nmod_mat(N.shape[0],N.shape[1],[int(x)%p for x in N.flat],p)
R,rk=md.rref(); cols=[]
for i in range(rk):
    cols.append(next(j for j in range(N.shape[1]) if R[i,j]))
print('rank',rk,'last column?',cols[-2:]==[nu,nu+1],flush=True)
assert cols[-2:]==[nu,nu+1]
R2,rk2=flint.nmod_mat(rk,N.shape[0],[int(x)%p for x in N[:,cols].T.flat],p).rref(); assert rk2==rk
rows=[next(j for j in range(N.shape[0]) if R2[i,j]) for i in range(rk)]
A=flint.fmpz_mat(rk,rk,[int(x) for x in N[np.ix_(rows,cols)].T.flat]); b=flint.fmpz_mat(rk,1,[0]*(rk-2)+[1,0]); print('solving exact',flush=True)
w=A.solve(b); print('solved',flush=True)
# Evaluate complete rational left certificate: no rank claims inferred from finite fields.
W=w.transpose(); C=flint.fmpq_mat(rk,M.shape[1],[int(x) for x in M[rows].flat]); result=W*C
actual=[result[0,i] for i in range(M.shape[1])]; print('nuisance nonzero',sum(x!=0 for x in actual[:nu]),'targets',actual[nu:],flush=True)
assert all(x==0 for x in actual[:nu]); assert actual[nu:]==[0,1,-1,1,0]
print('Exact rational row functional established',flush=True)
