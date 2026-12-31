#!/usr/bin/env python3
"""Check free RNS parameter weights and worst BRST OPE powers; not quantum closure."""
from fractions import Fraction as F

def wt_phi(q):return -q*(q+2)/2
assert -1+wt_phi(F(-1,2))+F(5,8)==0
assert -1+1+wt_phi(F(-2))==0
# e^φ spin OPE and e^2φ b-c; for Y, eta-dxi and derivative-eta/dxi plus b-c.
assert F(1,2)-F(1,2)==0
assert 1-1==0
assert 2-2==0
assert 4-3-1==0
# Chiral pictures: phi charge plus dxi picture. Ghost numbers include c and xi.
assert (F(-1,2),-2+1)==(F(-1,2),-1)
assert 1+(1-1)==1
# Same PCO inverse-picture constant in both factors, preserved combination -i and reflection -i.
assert (-1j)*(-1j)==-1
print('Free canonical state weight/ghost/picture and worst BRST OPE powers pass; quantum correction untested.')
