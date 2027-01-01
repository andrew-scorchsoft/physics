"""Exact mathematical checks of the D401 gauge/coordinate criterion (not a string amplitude)."""
import math
import sympy as S
import mpmath as mp

I = S.I
q2 = S.Rational(1, 2)
id2 = S.eye(2)
X = S.Matrix([[0, 1], [1, 0]])
Y = S.Matrix([[0, -I], [I, 0]])
Z = S.diag(1, -1)
G = []
for j in range(5):
    for a in (X, Y):
        G.append(S.kronecker_product(*([Z]*j + [a] + [id2]*(4-j))))
G[0] *= I
eye = S.eye(32)
eta = S.diag(-1, *([1]*9))
zero = S.zeros(32)
for a in range(10):
    for b in range(10):
        assert G[a]*G[b] + G[b]*G[a] == 2*eta[a, b]*eye

def slash(v):
    return sum((v[a]*G[a] for a in range(10)), zero.copy())

def dot(a, b):
    return (a.T*eta*b)[0]

def v(*entries):
    return S.Matrix(list(entries)+[0]*(10-len(entries)))

def d(v):
    return I*slash(v)

# Derive from metric variation, not from defining the answer as a commutator.
fixtures = [
    (v(1, 1), v(-q2, q2), v(1, 0, 1)),
    (v(1, 0, 0, 1), v(-q2, 0, 0, q2), v(1, 1)),
    (v(2, -1, 3), v(4, 2, -1), v(3, -5, 7, 2)),
]
for p, ell, k in fixtures:
    h = p*ell.T + ell*p.T
    div_h = h*eta*p
    tr_h = S.trace(eta*h)
    metric_delta = -I*slash(h*eta*k)/2 + I*slash(p*tr_h-div_h)/4
    K_spin = (slash(p)*slash(ell)-dot(p,ell)*eye)/4
    assert S.trace(K_spin) == 0
    K = dot(ell,k)*eye + K_spin
    q = p+k
    assert (metric_delta - K*d(k) + d(q)*K).applyfunc(S.expand)==zero
    for w in (0, S.Rational(1,4), -S.Rational(1,4), S.Rational(6,7)):
        Kw = K+w*dot(p,ell)*eye
        density_delta = metric_delta-w*I*dot(p,ell)*slash(p)
        assert (density_delta - Kw*d(k)+d(q)*Kw).applyfunc(S.expand)==zero
        if dot(k,k)==0 and dot(q,q)!=0:
            # Check cancellation on the whole null Dirac image without selecting a spinor.
            lam = slash(k)
            assert d(k)*lam == zero
            inv_dq = -I*slash(q)/dot(q,q)
            assert inv_dq*d(q) == eye
            assert inv_dq*density_delta*lam == -Kw*lam
print("10D Clifford, gauge commutator, density and sewn on-shell cancellation: pass")

# The finite collar integral; exact antiderivative as well as numerical values.
y,s = S.symbols('y s', positive=True)
r = (1-y)/(1+y)
assert S.simplify(S.diff(-r**s/2,y)-s*r**s/(1-y**2)) == 0
mp.mp.dps=40
for b in (mp.mpf('0.3'),mp.mpf('0.9'),mp.mpf('0.999')):
    for a in (mp.mpf(1),mp.mpf(2)):
        # y=(1-R)/(1+R) removes endpoint roundoff and gives Jacobian dR/(2R).
        rb=(1-b)/(1+b)
        ans=mp.quad(lambda rr: a*rr**(a-1)/2,[0,rb])
        assert mp.almosteq(ans,rb**a/2)
assert S.limit(r**s/2,s,0,dir='+')==S.Rational(1,2)
print("regular finite collar: pass")

# Reparametrisations and the Berezin sign.
T=S.Matrix([[1,2],[3,4]])
U=S.Matrix([[7,8],[9,12]])
A=S.Matrix([[4,-3],[1,5]])
C=S.Matrix([[3,2],[-1,4]])
eps=S.symbols('eps')
h1=(U-T).T
assert (U-A)-(T-A)==U-T
assert S.trace(U-(T-A))!=S.trace(U-T)
h=S.eye(2)+eps*h1
M=S.eye(2)+eps*C
assert S.simplify(M.det()/(M*h).det()-1/h.det())==0
assert S.diff(1/h.det(),eps).subs(eps,0)==-S.trace(h1)
print("matched source and Berezin coordinate shifts: pass")

mom=[v(1,1),v(1,-1),v(-1,0,1),v(-1,0,-1)]
ell=[v(-p[0]/2,*[x/2 for x in list(p)[1:]]) for p in mom]
assert sum(mom,S.zeros(10,1))==S.zeros(10,1)
assert all(dot(p,p)==dot(l,l)==0 and dot(p,l)==1 for p,l in zip(mom,ell))
for cs in ([2]*4,[0]*4,[1,-2,S.Rational(3,7),4]):
    n=len(cs)
    pairs=sum(8+cs[i]*dot(ell[i],mom[j])+cs[j]*dot(ell[j],mom[i])
              for i in range(n) for j in range(i+1,n))
    assert pairs==8*math.comb(n,2)-sum(cs)
    for i in range(n):
        assert sum(dot(ell[i],mom[j]) for j in range(n) if i!=j)==-1
a_l=S.Rational(2,256)+S.Rational(15,128)
a_0=S.Rational(16,128)
a_alt=S.Rational(2,256)+S.Rational(19,128)
assert a_l==a_0 and a_alt-a_0==S.Rational(1,32)
print("all-leg two-point Ward count; gauge-ledger difference: pass")
