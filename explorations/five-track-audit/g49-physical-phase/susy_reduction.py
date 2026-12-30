"""Symbolic six-block normalization, Berezin determinant, and independent
supercharge-closure check of the previously verified B-Ward coefficients.

Rerun with optional path to full_vector_certificate.py and its adjacent json.
Checks closure on bosons only.
"""
import runpy,sys
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
from collections import defaultdict
import sympy as s
import numpy as np

a,b,c,f,g1,g2=s.symbols("a b c f g1 g2", zero=False)
u=s.symbols("u", zero=False)
v=1/(c*u); r=1/(g1*v); z=1/(g2*v)
# a*u^2=1. All final formulas have even powers of u.
reduce=lambda t:s.cancel(t).subs(u**2,1/a).simplify()
ell=reduce(b*v*v)
q=reduce(f*r*z)
det=reduce(u**24*v**32*r**8*z**8)
assert ell==a*b/c**2 and q==c**2*f/(a*g1*g2)
assert det==1/(a**4*c**16*g1**8*g2**8)
print("Normalized pair (ell,q):",ell,q)
print("Berezin variable matrix determinant:",det)
kappa,zeta=s.symbols("kappa zeta",zero=False)
cases={
"Literal SWY 4.11":{a:-1,b:1,c:kappa,f:s.I,g1:s.I,g2:s.I},
"Literal SWY with flipped lambda suppression":{a:-1,b:-1,c:kappa,f:s.I,g1:s.I,g2:s.I},
"Euclidean chirality generic":{a:s.I*zeta,b:s.I*zeta,c:-s.I,f:s.I,g1:s.I,g2:s.I},
}
for label,sub in cases.items():
    print(label,tuple(s.simplify(t.subs(sub)) for t in (ell,q,det)))
print("Euclidean unique with printed mixed coefficients:",
      s.solve([ell.subs(cases["Euclidean chirality generic"])-1,
               q.subs(cases["Euclidean chirality generic"])-1],zeta))
assert s.solve([ell.subs(cases["Euclidean chirality generic"])-1,
               q.subs(cases["Euclidean chirality generic"])-1],zeta)==[(1,)]
# Coefficients at fixed common c=-i, printed f=g1=g2=i.
req={c:-s.I,f:s.I,g1:s.I,g2:s.I}
print("SUSY-compatible adjoint scalars:",s.solve([ell.subs(req)-1,q.subs(req)-1],(a,b)))
assert s.solve([ell.subs(req)-1,q.subs(req)-1],(a,b)) in ([(s.I,s.I)],{a:s.I,b:s.I})

base=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1] / 'g49-finite-fi/ward/full_vector_certificate.py'
with redirect_stdout(StringIO()):
    B=runpy.run_path(str(base))
G=B['G']; zero=B['z']; Ls=B['Ls']; Ns=B['NR']
def mult(L,R):
    out=[defaultdict(lambda:zero) for m in range(44)]
    for m,coeff in enumerate(L):
        for j,lc in coeff.items():
            for mon,rc in R[j].items():
                out[m][mon]+=lc*rc
    return [{mon:c for mon,c in row.items() if c} for row in out]
for i in range(2):
    LR=mult(Ls[i],Ns[i])
    assert not any(LR)
    print("Q",i,"squared on all bosons exactly zero (including FI)")
A=mult(Ls[0],Ns[1]); D=mult(Ls[1],Ns[0])
for m in range(44):
    assert all(A[m].get(mon,zero)+D[m].get(mon,zero)==zero
               for mon in set(A[m])|set(D[m]))
print("Q0,Q1 anticommutator exactly zero on all bosons")
