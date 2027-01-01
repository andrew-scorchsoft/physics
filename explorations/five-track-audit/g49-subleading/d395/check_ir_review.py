"""Independent D395 IR referee: rank, repeated loop, fixed-h asymptotics."""
import itertools
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import gamma, exp1
import sympy as sp

# Grounded incidence: multiedges of closed/open type, vertices I,D3,bulk.
# Two repeated-momentum open lines I -> D; zero other unconstrained transfers.
# A mixed graph uses closed I -> bulk, D -> bulk and open D -> I.
# Rows signed and columns labelled; only ordinary rows retained.
def reduced(vertices, edges, which, closed_only=False):
    nn = [(i, j) for i, j, typ in edges if not closed_only or typ=='c']
    return sp.Matrix([[int(i==v)-int(j==v) for i,j in nn] for v in which])

for verts,edges in [
    (['I','D'],[('I','D','o')]*2),
    (['I','D','C'],[('I','C','c'),('D','C','c'),('D','I','o'),('D','I','o')]),
    (['I','D','C','E'], [('I','D','o'),('D','C','c'),('C','E','c'),('E','I','c'), ('D','C','c')]),
]:
    ordinary = [v for v in verts if v != 'I']
    bulk = [v for v in verts if v in 'CE']
    q = reduced(verts,edges,ordinary)
    t = reduced(verts,edges,bulk,True) if bulk else sp.zeros(0,sum(e[2]=='c' for e in edges))
    assert q.rank()==len(ordinary) and t.rank()==len(bulk)
    L=len(edges)-q.rank(); T=sum(e[2]=='c' for e in edges)-t.rank()
    Eo=sum(e[2]=='o' for e in edges)
    Ec=len(edges)-Eo
    assert 4*L+6*T-2*len(edges)==2*Eo+8*Ec-4*(len(ordinary)-len(bulk))-10*len(bulk)
    print('rank/degree:',L,T,4*L+6*T-2*len(edges))

# Numerically integrate mass-regulated repeated loop, compare rearranged formula.
for m in [0.001,0.03,0.2]:
    L=1.7
    G=math.exp(L*m)*exp1(L*m)
    for k,formula in [(1,(1+L*m)*G-1),(2,1/L+m-(2*m+L*m*m)*G)]:
        val=quad(lambda t:t**k*math.exp(-L*t)/(t+m)**2,0,np.inf,epsabs=1e-11)[0]
        assert math.isclose(val,formula,rel_tol=1e-9,abs_tol=1e-11)
print('repeated loop and kinetic insertion formulas verified')

# Weak measure integral via R marginal: absent cutoff and finite moment.
for n,t,s in [(0,-1,0),(1,2,1),(2,-2,2),(0,0,-1)]:
    marginal = lambda R: 0 if R==0 else gamma(3+s)*R**(2*n+2+t-s)*math.exp(-R*R)/gamma(n+1.5)
    val=quad(marginal,0,np.inf,epsabs=1e-10)[0]
    closed=gamma(3+s)*gamma(n+1.5+(t-s)/2)/(2*gamma(n+1.5))
    assert math.isclose(val,closed,rel_tol=1e-9)
print('gamma moments checked by independent marginal quadrature')

# Saturation and tail for all possible counts, not limited to the original O(q) vertex set.
# With l<=8 and j<=2n, no singular small-r moment at fixed h>0.
N=0
for n,X,w,c,m,l,j in itertools.product(range(3),[0,1],range(9),range(9),range(9),range(9),range(5)):
    if j>2*n or l<m or (l-m)%2 or (w+m)%2: continue
    # SU4 center count; choosing invariant subset not necessary for bound.
    if (m-l+2*c)%4: continue
    b=-2*X+w+m
    t=sp.Rational(w-l,2)-j
    s=sp.Rational(c,2)+sp.Rational(l-m,4)
    P=X-sp.Rational(j,2)-sp.Rational(w+c,4)-sp.Rational(3*(m+l),8)
    assert b-t+s==-2*P
    assert 2*n+5+t>=1
    if X==1 and w+m>=2 or X==0: assert b+2*n+3>=2*n+3
    N+=1
print(N,'saturated count checks, including all positive powers above needed order')

# Pure-DD translated-formal examples. Fixed h cutoff H=1, use physical r
# and exact r integral by Laplace rescaling (x=hr) at fixed h. Numerics:
# q^b+2n+3 times ∫_0^1 h^(s−2n−4−t)∫x^(2n+5+t)e^(-x−(qx/h)^2)dx.
# Both q^(−2) h^4 and a formal lambda^8 insertion q^(−2) h²/r⁴ have finite
# q-normalized limits despite naive saddle orders. The latter is deliberately not physical.
def fixed_tail(q,n,t,s):
    p=2*n+5+t
    def outer(h):
        if h==0:return 0.0
        inner=quad(lambda x:x**p*math.exp(-x-(q*x/h)**2),0,60,epsabs=1e-10)[0]
        return h**(s-2*n-4-t)*inner/gamma(n+1.5)
    return quad(outer,0,1,epsabs=1e-9,limit=200)[0]

for t,s in [(0,4),(-4,2)]:
    expected=gamma(6+t)/(gamma(1.5)*(s-t-3))
    val=fixed_tail(0.00002,0,t,s)
    assert math.isclose(val,expected,rel_tol=0.005)
    print('normalized q limit (t,s):',t,s,'observed',val,'expected',expected)
print('all independent IR referee checks passed')
