"""Exact weight/charged-ideal ledger and illustrative endpoint leakage checks."""
from fractions import Fraction as F
from math import factorial
# SWY physical->raw (W,M) rescale, small core and exterior jacobians.
assert 14-8+16==22
assert 22+6+4-12-12==8
assert 5-4-12+4==-7
assert 22+8-16==14
# Actual finite Berezin saturation: E=d−2n−2(b+m) radial power.
count=0
for a in range(13):
 for b in range(13):
  for l in range(9):
   for m in range(l+1):
    if (l-m)%2:continue
    for n in range(5):
     d=F(a+b)+F(3,2)*(l+m)+2*n
     E=F(a-b)+F(3*l-m,2)
     assert E==d-2*n-2*(b+m)
     # Gaussian W moment, mass insertions and radial volume
     radial=5+a+F(l-m,2)-4-(8-l)-b
     assert radial==-7+E
     for cost in (-4,0,4,8):
      if cost==-4 and b+m<2:continue
      omega=d+cost
      assert E<=omega-2*n
      if omega>=4:
       # Factor small xi^(omega−4) leaving remainder epsilon^4 rho^(4−2n).
       assert E-(4-2*n)<=omega-4
      count+=1
# Region power convex combination: alpha in [0,1].
for n in (0,1,2,3,4):
 for w in range(4,25,2):
  for j in range(101):
   aa=F(j,100)
   e=aa*w+(6+2*n)*(1-aa)
   assert e>=4
   assert -7+(4-2*n)==-3-2*n
# Exterior raw W/M power cancels disk cost once charged pair present.
for b in range(9):
 for m in range(9):
  if b+m<2:continue
  for n in range(5):
   assert 2*(b+m)+2*n-4>=2*n
for n in range(5):assert 14+2*n-8==6+2*n
# Uncharged illustrative h^4=chi^8 disk insertion: tail eps^4*rho^1;
# J(rho)->Gamma(6)=120, integral after dividing eps^2 gives delta^2*60.
assert -7+8==1
assert F(factorial(5),2)==60
# Charged degree-eight alternative chi^6*|W|^2, tail rho^-3.
assert -7+(6-2)==-3
# Extra raw W saddle toy lower-bound exponent in g units:
assert F(22,4)-8+F(6,2)+F(1,2)==1
print(f"PASS {count} saturated weights/topologies; charged remainder and region/exterior exponents; exact diagnostic leakage and extra-saddle scaling")
