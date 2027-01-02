"""Exact charge/moment checks for the local extremal current lemma.

This is not a calculation of a global PCO section or a physical string
coefficient. Uses only Python's standard library.
"""
from fractions import Fraction as F
from itertools import combinations

s = [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
J = [((1,1,*a),-1) for a in s]
Wm = [((1,-1,0,0,0),-2),((-1,1,0,0,0),-2)]
W0 = [((1,1,0,0,0),0),((-1,-1,0,0,0),0)]
def e(a,b):
    q,g=a
    p,h=b
    return F(sum(x*y for x,y in zip(q,p))-g*h,4)
assert [[e(a,b) for b in J] for a in J] == [
    [int(i==j) for j in range(4)] for i in range(4)]
assert all(e(j,w)==-F(1,2) for j in J for w in Wm)
assert all([e(j,w) for w in W0]==[F(1,2),-F(1,2)] for j in J)
# One isolated endpoint: measure plus OPE exponents.
for m in range(1,5):
    for currents in combinations(J,m):
        for w in Wm+W0:
            power=m+sum(e(j,w) for j in currents)+sum(
                e(a,b) for a,b in combinations(currents,2))
            assert power >= F(m,2)
# Both -1 endpoints: twist exponent -1/2; opposite dots reach -2.
assert [[e(a,b)-F(1,2) for b in Wm] for a in Wm]==[[-1,-2],[-2,-1]]
# Once-raised pair worst excited-twist exponent -3/2.
assert [[e(a,b)-F(3,2) for b in W0] for a in W0]==[[-1,-2],[-2,-1]]
# Mixed raised/unraised pair: bound from sum of twist weights, not an OPE coefficient.
assert all(e(a,b)-1==-1 for a in Wm for b in W0)
for m in range(1,5):
    # worst exponent bound for a cluster at *both* -1 punctures
    for currents in combinations(J,m):
        power = m + sum(e(j,Wm[0])+e(j,Wm[1]) for j in currents)
        assert power==0  # no positive gain over pair confluence
# Moment coefficients: Gamma(2)=1, Gamma(1)=1, Gamma(3/2)=sqrt(pi)/2.
# a^{-1/2}=4*pi^{3/2} sqrt(y), sqrt(a)=1/(4*pi^{3/2} sqrt(y)).
mean_U_factor = F(1,F(1,2))*4   # coefficient of pi*sqrt(y)
mean_inv_U_factor = F(1,F(1,2))*F(1,4) # coefficient of pi^-2*y^-1/2
assert mean_U_factor == 8 and mean_inv_U_factor == F(1,2)
assert F(1,8)*mean_U_factor == 1  # scalar disk leading slope coefficient
# phase, Qkin_1=Qkin_2=alpha' h. |P+Q|^2=2h+2z.
assert (2-2*mean_inv_U_factor, -2*mean_inv_U_factor)==(1,-1)
# Fused cluster weight: doubled matter spin and ghost charges.
for m in range(5):
    for currents in combinations(J,m):
        spin = [sum(j[0][i] for j in currents) for i in range(5)]
        ghost = -4-m # two -1 picture endpoints + m currents
        h_spin = F(sum(x*x for x in spin),8)
        h_phi = -F(ghost*(ghost+4),8)
        assert h_spin+h_phi==0
print("Passed: exact OPE powers, single/double endpoint bounds and radial ratios.")
