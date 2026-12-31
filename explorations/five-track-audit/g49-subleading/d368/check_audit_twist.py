"""Independent real ND genus-one normalization and genus-two first overlap.
No integration of a six-point SFT vertex.
"""
import sympy as sp
import mpmath as mp
mp.mp.dps=55

z,x,A=sp.symbols('z x A')
P=z*(z-x)*(z-1)
T=((z-x)/(2*P)-sp.diff(P,z,2)/(4*P)+sp.diff(P,z)**2/(8*P**2)+A/P)/2
res=sp.factor(sp.residue(T,z,x))
R=sp.symbols('R')
A4=(x-1+R)/2
assert sp.simplify(res.subs(A,A4)-(1-2*R)/(8*x*(1-x)))==0
# log derivative of ground amplitude via K' identity
dlog=-(1/x-1/(1-x))/8-(R/(2*x*(1-x))-1/(2*x))/2
assert sp.simplify(dlog-res.subs(A,A4))==0
# B.9 scalar coefficient stripping CD and spin epsilon product.
b9=(1-R/(1-x))/(16*x)
assert sp.simplify(-A4/(8*x*(1-x))-b9)==0
print("genus-one T Ward residue, ground normalization and B.9 elliptic coefficient match")

# Real ordered roots 0,a,b,c,d; all intervals have positive P in this frame.
b,c,d=map(mp.mpf,["0.25","0.6","1"])
def poly(roots,z):
    return mp.fprod(z-r for r in roots)
def mat_sol(a):
    rr=(mp.mpf(0),a,b,c,d)
    AA=(rr[0],rr[2],rr[4]); BB=(rr[1],rr[3])
    S=sum(AA)
    def period(fn,left,right):
        others=[r for r in rr if r!=left and r!=right]
        def intg(t):
            zz=left+(right-left)*mp.sin(t)**2
            return 2*fn(zz)/mp.sqrt(mp.fprod(abs(zz-r) for r in others))
        return mp.quad(intg,[0,mp.pi/2])
    ints=((rr[0],a),(b,c))
    W=mp.matrix([[period(lambda q:j(q),*iv) for j in (lambda q:1,lambda q:q)] for iv in ints])
    L=mp.matrix([period(lambda q:poly(BB,q)/2,*iv) for iv in ints])
    M=mp.matrix([period(lambda q:(poly(BB,q)*(2*q-S)+poly(AA,q))/2,*iv) for iv in ints])
    C=mp.lu_solve(W,-M)
    D=mp.lu_solve(W,-L)
    assert abs(C[1]-D[0])<mp.mpf("1e-49"), (C,D)
    def amb(z,w):
        return C[0]+C[1]*z+D[0]*w+D[1]*z*w
    def rat(z,w):
        return (poly(AA,z)*poly(BB,w)+poly(AA,w)*poly(BB,z))/(2*(z-w)**2)+amb(z,w)
    for w in (mp.mpf("1.2"),mp.mpc(2,1)):
        for iv in ints:
            assert abs(period(lambda q:rat(q,w),*iv))<mp.mpf("1e-47")
    def pprime(z):return mp.fprod(z-r for r in rr if r!=z)
    # Magnitudes of excited twist coefficients stripped alpha'/2; no spin/ghost.
    surv=amb(b,d)/mp.sqrt(abs(pprime(b)*pprime(d)))
    collapse=rat(rr[0],a)/mp.sqrt(abs(pprime(rr[0])*pprime(a)))
    return C,D,surv,abs(a*collapse)
X=(c-b)/(d-b)
A4z=(d-b)*(X-1+mp.ellipe(X)/mp.ellipk(X))/2
P4=(b,c,d)
target=A4z/mp.sqrt(abs(poly((c,d),b)*poly((b,c),d)))
print("quartic target stripped excited ratio",mp.nstr(target,16))
last=mp.inf
for a in (mp.mpf("0.01"),mp.mpf("0.001"),mp.mpf("0.0001"),mp.mpf("0.000001")):
    C,D,surv,collapse=mat_sol(a)
    err=abs(surv-target)
    assert err<last
    last=err
    print("a",mp.nstr(a,6),"A00",mp.nstr(C[0],8),"A01",mp.nstr(D[0],8),
          "A11",mp.nstr(D[1],12),"surv error",mp.nstr(err,6),
          "collapsed a*G",mp.nstr(collapse,12))
assert last<mp.mpf("0.00002") and abs(collapse-mp.mpf("0.5"))<mp.mpf("0.00002")
print("genus-two first DD overlap: surviving quartic normalized kernel; collapsed pair alpha'/4a")

# Fresh all-finite kernel reconstruction from the infinity expansion, instead
# of solving separate endpoint-normalization systems as check_twist_kernel.
rr=tuple(map(mp.mpf,range(6))); AA=rr[::2]; BB=rr[1::2]
def period(fn,i):
    left,right=rr[2*i:2*i+2]
    others=[r for r in rr if r!=left and r!=right]
    def fn2(t):
        u=left+(right-left)*mp.sin(t)**2
        return 2*fn(u)/mp.sqrt(mp.fprod(abs(u-r) for r in others))
    return mp.quad(fn2,[0,mp.pi/2])
W=mp.matrix([[period(lam,i) for lam in (lambda q:1,lambda q:q)] for i in (0,1)])
L=mp.matrix([period(lambda q:(poly(AA,q)+poly(BB,q))/2,i) for i in (0,1)])
M=mp.matrix([period(lambda q:(poly(AA,q)*(2*q-sum(BB))+poly(BB,q)*(2*q-sum(AA)))/2,i) for i in (0,1)])
C,D=mp.lu_solve(W,-M),mp.lu_solve(W,-L)
assert abs(C[1]-D[0])<mp.mpf("1e-48")
def ratio(z,w):
    return (poly(AA,z)*poly(BB,w)+poly(AA,w)*poly(BB,z))/(2*(z-w)**2)+C[0]+C[1]*z+D[0]*w+D[1]*z*w
for w in (mp.mpf("5.2"),mp.mpc(2,1)):
    for i in range(3):
        assert abs(period(lambda q:ratio(q,w),i))<mp.mpf("1e-47")
v1,v2=ratio(0,1)*ratio(2,3),ratio(0,3)*ratio(1,2)
assert abs(v1-mp.mpf("163.58058838843385629"))<mp.mpf("1e-17")
assert abs(v2-mp.mpf("3.6795981561857416627"))<mp.mpf("1e-17")

# Direct epsilon sums with both target-space Wick pairings.
from itertools import product
eps=lambda a,b:(1 if (a,b)==(0,1) else -1 if (a,b)==(1,0) else 0)
u,v=sp.symbols('U V')
def left_spin(i,j,k,l):
    ans=0
    for a,b,c,d in product(range(2),repeat=4):
        s=(a,b,c,d)
        ans+=eps(s[i],s[j])*eps(s[k],s[l])*(eps(a,b)*eps(c,d)*u-eps(a,d)*eps(b,c)*v)
    return ans
assert left_spin(0,1,2,3)==4*u+2*v
assert left_spin(0,3,1,2)==-2*u-4*v
assert eps(0,0)==0
S=14*v1+10*v2
g6=(2*mp.pi)/mp.sqrt(abs(mp.det(2*W)))*mp.fprod(abs(z-w)**(-mp.mpf(1)/8) for z,w in __import__('itertools').combinations(rr,2))
# Ground amplitude differs by fixed contour phase only when all roots finite.
assert abs(g6-mp.mpf("1.0013362851471497216"))<mp.mpf("1e-18")
assert abs(S-mp.mpf("2326.9242189999314047"))<mp.mpf("1e-16")
print("all-finite reconstructed pair products",mp.nstr(v1,22),mp.nstr(v2,22),
      "spin sum",mp.nstr(S,22))
