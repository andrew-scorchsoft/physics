"""Independent review of one-closed spectator, transverse polarization and odd spin."""
import sympy as s
from itertools import permutations, combinations_with_replacement
a,u,z,k,eps=s.symbols('a u z k eps',positive=True)
I=s.I
# Recompute b-antighost contour contraction by explicit Grassmann Wick recursion.
V=lambda xs:s.prod(xs[i]-xs[j] for i in range(len(xs)) for j in range(i+1,len(xs)))
def bwick(q,xs):
    return s.Add(*(s.Integer(-1)**i*V(xs[:i]+xs[i+1:])/(q-xs[i]) for i in range(len(xs))))
w,ww,t=s.symbols('w ww t')
# c(w) d^2 c(w) c(ia) c(-ia) represented by derivative of second coordinate.
raw=s.diff(bwick(t,[w,ww,I*a,-I*a]),ww,2)
# Combine derivative poles after taking derivative-position coincidence.
raw=s.factor(raw.subs(ww,w))
# local contour around w picks the simple pole (third-order pole no residue).
res=s.factor(s.residue(raw,t,w))
C=V([w,I*a,-I*a])
assert s.simplify(res-s.diff(C,w,2))==0
Hp=-I*(res.subs(w,I*u)+res.subs(w,-I*u))/2
assert s.simplify(Hp-4*a)==0
Pb=-(s.diff(C,w).subs(w,I*u)-s.diff(C,w).subs(w,-I*u))/2
# Ward ∂φ contracted with charge -1 at ±ia in flat UHP coordinate
W=s.factor(C*(1/(w-I*a)+1/(w+I*a)))
Pw=W.subs(w,I*u)-W.subs(w,-I*u)
assert s.simplify(Pb-4*a*u)==0 and s.simplify(Pw+8*a*u)==0
assert s.simplify(s.diff(Pb+Pw,u)+Hp)==0
# Explicit CKV local coordinate disk→UHP
q=s.symbols('q')
mapz=I*a*(1-I*q)/(1+I*q)
fp=s.diff(mapz,q).subs(q,0)
fpp=s.diff(mapz,q,2).subs(q,0)
assert s.simplify(fp-2*a)==0
assert s.simplify(fpp+4*I*a)==0
# c' transformation in UHP: ∂q c(q)=∂z c(z)−f''/f'^2 c(z);
# c-proportional piece cannot contribute at the coincident primary.
assert s.simplify(-fpp/fp**2-I/a)==0
N=(s.diff(C,w).subs(w,I*a)-s.diff(C,w).subs(w,-I*a))/2
assert s.simplify(N+4*a*a)==0
assert s.simplify(s.integrate(Hp,(u,a/5,3*a/5))/N+s.Rational(2,5))==0

# Physical ghost sign from the null transverse polarization, NOT assuming
# a BPZ oscillator metric. Use two transverse Euclidean complex null vectors.
K=s.Matrix([0]*8+[1,I]); L=s.Matrix([0]*8+[s.Rational(1,2),-I/2])
assert (K.T*K)[0]==(L.T*L)[0]==0 and (K.T*L)[0]==1
E=s.eye(10)-K*L.T-L*K.T
assert E.trace()==8
for p in [-1,1,3,5,7]:
    R=s.diag(*([1]*(p+1)+[-1]*(9-p)))
    assert R*K==-K
    assert (R*E).trace()-R.trace()==2
    assert (R*E).trace()==2*(p-3)

# Independent exterior algebra check: physical symmetric metric insertion
# times any four DD zero modes is zero when trying to saturate six.
def wedge(a,b):
    if set(a)&set(b): return 0,()
    n=sum(i>j for i in a for j in b)
    return (-1)**n,tuple(sorted(a+b))
theta=range(6)
H=lambda i,j:s.symbols('H%d_%d'%(min(i,j),max(i,j)))
for ids in permutations(theta,4):
    val=0
    for i in theta:
        for j in theta:
            sign,idx=wedge((i,), (j,))
            sign2,idx2=wedge(idx,ids)
            if len(idx2)==6: val+=sign*sign2*H(i,j)
    assert s.simplify(val)==0
# Moving dimensionless cutoff: K_d(L,0) proportional to L^(1-d/2)
d=s.symbols('d',integer=True,positive=True)
L0=s.symbols('L0',positive=True)
Phi=s.symbols('Phi')
K0=L0**(1-d/2)/(d/2-1)
Kmove=K0*s.exp(-Phi*(1-d/2)/2)
assert s.simplify(s.diff(Kmove,Phi).subs(Phi,0)/K0-(d-2)/4)==0
print('D385 closed spectator independent Wick, CKV map, physical ghost trace, DD6 exterior and moving cutoff: PASS')
