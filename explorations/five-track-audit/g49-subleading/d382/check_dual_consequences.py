"""Exact conditional 3D/M2 polarization and unit conversion checks.
This does not compute the unknown half-order coefficient.
"""
import itertools
import math
import sympy as S
import mpmath as mp

# Generic complexified 3D four-particle spinor frame with conservation.
# p_i=lambda_i lambda_i and sum_i p_i=0.
c=S.Rational(3,5); d=S.Rational(4,5); I=S.I
L=S.Matrix([[1,0,I*c,-I*d],[0,1,I*d,I*c]])
assert L.rank()==2 and L*L.T==S.zeros(2)
assert L.nullspace() and all((L*v)==S.zeros(2,1) for v in L.nullspace())
br=lambda i,j:L[:,i].row_join(L[:,j]).det()
s,t,u=br(0,1)**2,br(0,2)**2,br(0,3)**2
assert s+t+u==0
assert br(2,3)**2==s and br(1,3)**2==t and br(1,2)**2==u

# Construct delta^8(Q) as a polynomial on sixteen exterior generators,
# with leg-major ordering. No on-shell helicity identities used here.
def mul(A,B):
    out={}
    for x,cx in A.items():
        for y,cy in B.items():
            if x&y:continue
            # sign moving y factors through the later factors already in x.
            sign=sum((x>>(k+1)).bit_count() for k in range(16) if (y>>k)&1)
            z=x|y
            out[z]=out.get(z,0)+(-1)**sign*cx*cy
    return {k:S.simplify(v) for k,v in out.items() if S.simplify(v)!=0}
Q={0:S.Integer(1)}
for R in range(4):
    for alpha in range(2):
        Q=mul(Q,{1<<(4*j+R):L[alpha,j] for j in range(4) if L[alpha,j]})
def mon(choices):
    return sum(1<<(4*i+r) for i,rr in enumerate(choices) for r in rr)
phot=Q[mon(((0,1,2,3),(0,1,2,3),(),()))]
assert S.simplify(phot-s*s)==0

# Two orthonormal real scalar species in one complex SU(4) antisym pair.
p=(0,1);q=(2,3)
A=((p,1/S.sqrt(2)),(q,1/S.sqrt(2)))
B=((p,I/S.sqrt(2)),(q,-I/S.sqrt(2)))
def vertex(states):
    return S.simplify(sum(S.prod(k for _,k in z)*Q.get(mon([r for r,_ in z]),0)
                          for z in itertools.product(*states)))
ident=vertex((A,A,A,A));mix=vertex((A,A,B,B))
assert S.simplify(ident-(s*s+t*t+u*u)/2)==0
assert S.simplify(mix+t*u)==0
print("3D scalar Grassmann amplitude: photon",phot,"AAAA",ident,"AABB",mix)

# Independent Nambu-Goto quartic coefficient in canonical scalar fields:
# L4 = (∂phiI·∂phiJ)^2/(4T2) - (∂phiI)^2(∂phiJ)^2/(8T2).
# For identical external scalars each dot-pairing has Wick multiplicity 8.
T2,ss,tt=S.symbols("T2 s t",nonzero=True)
uu=-ss-tt
dots={(0,1):-ss/2,(2,3):-ss/2,(0,2):-tt/2,(1,3):-tt/2,
      (0,3):-uu/2,(1,2):-uu/2}
dot=lambda i,j:dots[tuple(sorted((i,j)))]
def ng_coeff(spec):
    total=0
    for i,j,k,l in itertools.permutations(range(4)):
        # first term (∂I·∂J)(∂I·∂J)
        if spec[i]==spec[k] and spec[j]==spec[l]:
            total+=dot(i,j)*dot(k,l)/(4*T2)
        # second term (∂I·∂I)(∂J·∂J)
        if spec[i]==spec[j] and spec[k]==spec[l]:
            total-=dot(i,j)*dot(k,l)/(8*T2)
    return S.factor(total)
assert S.simplify(ng_coeff((0,0,0,0))-(ss*ss+tt*tt+uu*uu)/(4*T2))==0
assert S.simplify(ng_coeff((0,0,1,1))+tt*uu/(2*T2))==0
print("Independent Nambu-Goto scalar ratios verified.")

# Dimensionful scales, common asymptotic metric.
g,ls,rho=S.symbols("g ls rho",positive=True)
Lb=2*S.pi*rho*ls
gA=g/rho
lp=(gA*ls**3)**S.Rational(1,3)
RA=ls/rho
R11=gA*ls
a=S.simplify(RA*R11/lp**2)
Mpl=g**(-S.Rational(1,4))/ls
T3=1/(8*S.pi**3*g*ls**4)
T2expr=1/(4*S.pi**2*gA*ls**3)
assert S.simplify(Lb*T3-T2expr)==0
assert S.simplify(T2expr-1/(4*S.pi**2*lp**3))==0
assert S.simplify(Mpl**-8/Lb-lp**7/(2*S.pi*a))==0
assert S.simplify(2*S.pi*RA/R11-2*S.pi/g)==0
print("Dimensionful factors: a =",a,"Mpl^-8/L = lp^7/(2pi a).")

# Fixed-a generalized Mellin charge-one scalar kernel: no relative
# half-power after stripping its leading asymptotic. Check several p
# (including half-integers) numerically.
mp.mp.dps=50
v=mp.mpf("1.7")
for p0 in ("-1","-.5","0",".5","1","1.5","2"):
    p=mp.mpf(p0)
    nu=p-mp.mpf(".5")
    for y in (mp.mpf(20),mp.mpf(60),mp.mpf(150)):
        aa=2*mp.pi**2*y/v
        bb=v*y/2
        # two sign-pairs, positive k=1. Remove exponential stably.
        scaled=4*mp.sqrt(v*y/(2*mp.pi))*(bb/aa)**(nu/2)*mp.besselk(nu,2*mp.pi*y)*mp.exp(2*mp.pi*y)
        leading=4*mp.sqrt(v/(2*mp.pi))*(v*v/(4*mp.pi**2))**(nu/2)*mp.mpf(".5")
        ratio=scaled/leading
        # Kν asymptotic relative term (4ν²-1)/(16πy)
        corr=(4*nu*nu-1)/(16*mp.pi*y)
        assert abs(ratio-1-corr)<mp.mpf(".5")/y**2
print("Fixed-area neutral polynomial KK kernel: integer relative expansion check.")

# A legitimate joint large original circle path can counterfeit half-order.
y=S.symbols("y",positive=True)
apath=y**(-S.Rational(1,2))
rho_path=S.simplify(y**(-S.Rational(1,4))*apath**(-S.Rational(3,4)))
assert rho_path==y**S.Rational(1,8)
assert S.simplify(S.sqrt(y)*((1+apath)-1))==1
h,C,D=S.symbols("h C D")
F=lambda a0:1+h/S.sqrt(y)+C*a0+D*a0*a0
rich=2*F(apath/2)-F(apath)
assert S.simplify(S.sqrt(y)*(rich-1)-h)==-D/(2*S.sqrt(y))
print("Joint limit counterfeit and two-area test checked exactly.")
