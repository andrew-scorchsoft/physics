"""Pure jets and transverse shell margin for ODD-TAIL. Python standard library."""
from itertools import product
from check_dd import F, A, weyl, wedge, tensor
from collections import Counter

D5 = weyl(5)
weights = [wedge(F, n) for n in range(17)]
hits = {}
for a, f in product(range(4), range(3)):
    if 4*a+6*f >= 16:
        continue
    other = Counter({(0,)*5: 1})
    for rep in [A]*a + [F]*f:
        other = tensor(other, Counter(rep))
    for n in range(1, 16-4*a-6*f):
        if (n+f) % 2:
            continue
        ch = tensor(other, weights[n])
        mult = sum(sign*ch[u] for u, sign in D5.items())
        if mult:
            hits[a, f, n] = mult
assert hits == {(1, 1, 1): 1, (0, 2, 2): 1, (3, 0, 2): 1}
for p, q in product(range(33), repeat=2):
    m = p+q-1
    if m < 0 or (p,q) == (1,0):
        continue
    exponent = -4*m-2*q-2*int((p,q)==(0,1))
    assert exponent+2 <= -2
print('PASS: full-16 pure jets',hits,'and two-power outer margin')

# Test the weight of terms in a regular odd coordinate change. The term
# with no fluctuation belongs to the background. Among all other terms
# only A*tau can have weight <3/2, in quarter units.
danger = {(a, f, n) for a, f, n in product(range(4), range(4), range(17))
          if a+f > 0 and (f+n)%2 and 4*a+6*f+n < 6}
assert danger == {(1,0,1)}
# Exact scalar two-level triangular change, two parent and two child
# odd generators. B_y acts componentwise on each colour direction.
from fractions import Fraction
for bp, bc, x, z in product(range(-2, 3), repeat=4):
    # tau = t. Child mean = t + u + bp*x*t.
    # v' = v + bc*z*(t+u+bp*x*t). Parent off-block shift is independent.
    parent_remainder = [bc*z*(1+bp*x)-bp*z,bc*z]
    assert parent_remainder == [(bc-bp)*z+bc*bp*x*z,bc*z]
# Exponents in eps at s=eps**(-t), R=eps**(-r). All inequalities
# are affine, so the three vertices of 0<=t<=r<=1 suffice.
for t,r in [(0,0),(0,1),(1,1)]:
    tau = Fraction(3,2)-Fraction(5,4)*r
    assert tau >= (1-t)/4 and tau >= Fraction(3,2)*(1-r)
    assert tau >= 1-r and Fraction(3,2)-r >= Fraction(1,4)
    assert 2*(1-t) >= Fraction(3,2)*(1-t)
print('PASS: unique shear, two-level remainder and power margins')
