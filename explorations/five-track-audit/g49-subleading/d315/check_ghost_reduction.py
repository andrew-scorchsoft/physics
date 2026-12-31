"""Check D312's generic auxiliary projection before using it for D315.

Falsifiers include a disagreement with any unreduced determinant, failure of
PCO exchange symmetry, or failure of the stated section limit.
Run from physics/ or supply the path to d312/check_four_ghost.py as argv[1].
"""
import contextlib
import io
import runpy
import sys
from pathlib import Path


import sympy as s
from sympy.polys.rings import ring

_, u, p, q = ring('u,p,q', s.ZZ)
W = p - q
def columns(v):
    # Combine the eta and b columns at *one* insertion, absorbing the local
    # phi factor and clearing u^2 v^3 (v-u). E is first differentiated with its
    # weight 1, then receives the extra unit for its total weight of 2.
    scale = u**2 * v**3 * (v-u) * ((v-1)*(v-u))**4
    b = [(u**2,v**2*(v-u)), (v**2-(v-u)**2,v**2*(v-u)**2), (1,v**2*(v-1))]
    result = {}
    for i,z in enumerate((1,u)):
        for j,(num,den) in enumerate(b):
            base = (scale*num*(z**2-(v-z)**2)).exquo(den*z**2*(v-z)**2)
            extra = (-2*scale*num).exquo(den*(v-z)**3)
            result[i,j] = (base, base.diff(v)-3*base.exquo(v)-base.exquo(v-u)+extra)
    return result

left,right = columns(p),columns(q)
den = 16*(p-u)*(q-u)*u**4*p**3*q**3*(1-u)**4*W**6
def contraction(i,j,k,l):
    # For W^-4, d_p = -4 W^-5, d_q = 4 W^-5, d_p d_q = -20 W^-6.
    a,ap = left[i,j]
    b,bq = right[k,l]
    return W**2*ap*bq+4*W*(ap*b-a*bq)-20*a*b

def minor(j,l):
    return (contraction(0,j,1,l)-contraction(0,l,1,j)
           -contraction(1,j,0,l)+contraction(1,l,0,j))
m0,m1,m2 = minor(1,2),minor(2,0),minor(0,1)
raw = (-u*m0-m1-m2, m0, m1)
U,P,Q = s.symbols("u p q")
symbols = (U,P,Q)
out = []
for label,poly in zip(('A','u','X'),raw):
    numr,denr = poly.cancel(den)
    assert numr * den == poly * denr
    value = s.factor(numr.as_expr(*symbols))/s.factor(denr.as_expr(*symbols))
    assert s.cancel(value-value.xreplace({P:Q,Q:P})) == 0
    print(label,value,flush=True)
    out.append(value)
assert out[2] == s.Rational(1,16)
for f,expected in zip(out,[1,-2/U,1]):
    assert s.cancel(s.limit(f.subs(P,1),Q,s.oo) - expected/16)==0
print('p/q exchange, X and section limit checks passed.')

reference = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / 'd312' / 'check_four_ghost.py'
with contextlib.redirect_stdout(io.StringIO()):
    coefficients = runpy.run_path(str(reference))['coefficients']
R=s.Rational
tests = [(x,y,z) for x in [R(1,3),R(2,5),R(5,7)]
         for y,z in [(x/2,(1+x)/2),(x/3,(2+x)/3),(R(-1,2),R(3,2))]]
tests.extend([(R(7,11),R(3,17),R(-1,5)), (R(-2,3),R(7,5),R(11,3))])
for point in tests:
    got = [x.xreplace(dict(zip(symbols,point))) for x in out]
    expected = coefficients(*point)
    assert got == expected,(point,got,expected)
    print('PASS',point,got)
print('All',3*len(tests),'exact coefficients matched the full determinant.')
