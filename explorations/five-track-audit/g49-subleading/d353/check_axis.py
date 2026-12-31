"""D353. Exact counterexample on ONE photon axis: a regular first-order operator, polynomial in chi, lambda
and J, solves every row of the dotted identity with P=(0,0,1), q=delta=0, so I_J=1. It contains
lambda^3 d/dJ. Parallel photons alone therefore do not fix I_J. Exact Gaussian rationals, no prime.
Written by the hostile reader of ROWS.md and kept as they left it, apart from the assertion at the end."""
from fractions import Fraction as Fr
import random, itertools
class G:
    __slots__=('a','b')
    def __init__(s,a,b=0): s.a=Fr(a);s.b=Fr(b)
    def __add__(s,o): return G(s.a+o.a,s.b+o.b)
    def __mul__(s,o): return G(s.a*o.a-s.b*o.b,s.a*o.b+s.b*o.a)
    def z(s): return s.a==0 and s.b==0
i_=G(0,1)
def g(x): return x if isinstance(x,G) else G(x)
def add(*t):
    r={}
    for x in t:
        for k,v in x.items(): r[k]=r[k]+v if k in r else v
    return {k:v for k,v in r.items() if not v.z()}
def sc(c,x): c=g(c); return {k:c*v for k,v in x.items()}
# key: (Jpow, tuple sorted lambda)
def srt(t):
    t=list(t); s=1
    if len(set(t))<len(t): return 0,()
    for a in range(len(t)):
        for b in range(len(t)-1-a):
            if t[b]>t[b+1]: t[b],t[b+1]=t[b+1],t[b]; s=-s
    return s,tuple(t)
def mul(x,y):
    r={}
    for (m,s),v in x.items():
        for (n,t),u in y.items():
            e,k=srt(s+t)
            if e: 
                kk=(m+n,k); c=G(e)*v*u; r[kk]=r[kk]+c if kk in r else c
    return {k:v for k,v in r.items() if not v.z()}
def dl(i,x): return {(m,s[:s.index(i)]+s[s.index(i)+1:]):G((-1)**s.index(i))*v for (m,s),v in x.items() if i in s}
def dJ(x): return {(m-1,s):G(m)*v for (m,s),v in x.items() if m}
lam=lambda i:{(0,(i,)):G(1)}
J={(1,()):G(1)}; one={(0,()):G(1)}
B=[]
for j in range(6):
    m=[[G(0)]*4 for _ in range(4)]; k=j%3;a,b=(k+1)%3,(k+2)%3
    e,f=(G(1),G(1)) if j<3 else (G(0,1),G(0,-1))
    m[a][b]=e;m[b][a]=G(-1)*e;m[3][k]=f;m[k][3]=G(-1)*f;B.append(m)
L=[add(*[sc(G(0,Fr(1,2))*m[a][b],mul(lam(a),lam(4+b))) for a in range(4) for b in range(4)]) for m in B]
random.seed(2); chi=[Fr(random.randint(-5,5),random.randint(1,3)) or Fr(1) for _ in range(6)]
h=sum(c*c for c in chi)
Z=add(*[sc(c,l) for c,l in zip(chi,L)]); LL=add(*[mul(l,l) for l in L]); R=add(sc(3,mul(Z,Z)),sc(-h/2,LL))
JJ=mul(J,J); JZ=mul(J,Z)
def dR(a): return add(sc(6,mul(Z,L[a])),sc(-chi[a],LL))
def comb(c2,c1,c0,n): # c2 J^2/h^n + c1 JZ/h^(n+1) + c0 R/h^(n+2), and chi-derivs
    f=add(sc(c2/h**n,JJ),sc(c1/h**(n+1),JZ),sc(c0/h**(n+2),R))
    d=[add(sc(-2*n*c2*chi[a]/h**(n+1),JJ),sc(c1/h**(n+1),mul(J,L[a])),sc(-2*(n+1)*c1*chi[a]/h**(n+2),JZ),sc(c0/h**(n+2),dR(a)),sc(-2*(n+2)*c0*chi[a]/h**(n+3),R)) for a in range(6)]
    return f,d
w,dw=comb(Fr(1),Fr(2),Fr(1),2); N,dN=comb(Fr(0),Fr(0),Fr(1),1)   # P=(0,0,1): I_J=1
row=4 # D for y_0 ~ covariant D_{x,0}
U=[dl(row,l) for l in L]
D=lambda f,d: add(mul(J,dl(row,f)),*[sc(Fr(1,2),mul(U[a],d[a])) for a in range(6)])
assert not D(w,dw)
z=[[add(*[]) for _ in range(4)] for _ in range(4)]
Mz=[[sum((G(chi[j])*B[j][a][b] for j in range(6)),G(0)) for b in range(4)] for a in range(4)]
x=[lam(k) for k in range(4)]; y=[lam(4+k) for k in range(4)]
m=lambda *t: (t[0] if len(t)==1 else mul(t[0],m(*t[1:])))
i=G(0,1)
def build(cJ1,cJ2,cy):
    VJ=add(*[sc(G(-3)*Mz[0][k],mul(J,x[k])) for k in (1,2,3)],sc(G(0,Fr(-3,2)),m(x[2],x[3],y[1])),sc(G(0,-1),m(x[1],x[2],y[3])))
    V={}
    V[0]=add(sc(G(2)*Mz[1][3],m(x[1],x[3])),sc(G(-1)*Mz[2][3],m(x[2],x[3])))
    V[1]=sc(G(-2)*Mz[0][3],m(x[1],x[3])); V[2]=sc(Mz[0][3],m(x[2],x[3]))
    V[3]=add(sc(G(2)*Mz[0][1],m(x[1],x[3])),sc(G(-1)*Mz[0][2],m(x[2],x[3])))
    pf=Mz[0][1]*Mz[2][3]+G(-1)*Mz[0][2]*Mz[1][3]+Mz[0][3]*Mz[1][2]
    V[4]=sc(G(0,6)*pf,J); return VJ,V,pf
VJ,V,pf=build(0,0,0); assert (pf+G(h)).z()
V1w=add(mul(VJ,dJ(w)),*[mul(c,dl(k,w)) for k,c in V.items()])
DN=D(N,dN)
# want -2 D(N/h) * kappa + V1w = 0  (row normalisation kappa from D_{x,0} = kappa' * D_{y0})
ratio=None
for k in V1w:
    if k in DN: 
        q=V1w[k]; r=DN[k]; n=r.a**2+r.b**2; ratio=q*G(r.a/n,-r.b/n); break
print('chi',[str(c) for c in chi],'h',h,' terms',len(V1w),len(DN),'ratio',ratio.a,ratio.b)
print('V1 w = ratio * D(v^2/h) exactly:', not add(V1w,sc(G(-1)*ratio,DN)))
print('(J power, lambda degree) rows hit:',sorted({(a,len(b)) for a,b in DN}))
assert not add(V1w,sc(G(-1)*ratio,DN)) and {(a,len(b)) for a,b in DN}=={(0,5),(1,3)}
