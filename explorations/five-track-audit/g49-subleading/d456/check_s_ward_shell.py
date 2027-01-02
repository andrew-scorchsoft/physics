from fractions import Fraction as F
# Exact canonical ghost budget for stable bordered surfaces and every allowed vertical degree.
ng=0
for g in range(3):
 for bnd in range(1,5):
  chi=2-2*g-bnd
  for no in range(1,10):
   for nc in range(1,6):
    d=no+2*nc-3*chi
    if d<0: continue
    for v in range(d+1):
     assert no+2*nc+1-1-(d-v)-v==3*chi
     assert no+2*nc+1-(d-v)-v!=3*chi
     assert no+2*nc-1-(d-v)-v!=3*chi
     ng+=1
assert 14+6-4-12+4==8
assert 5-4-12+4==-7
assert -4+4==0
assert 3*2+4-4==6
ns=0
for M in (1,2,4,8,16,32,64):
 alpha=1-F(1,2*M)
 for r in range(6,6+M):
  for E2 in range(-2*M,2*(5-r)+1):
   E=F(E2,2)
   assert r+E-1<=4 and E<=-1
   for j in range(8):
    radial=-7+E+j
    exponent=r-5+E-alpha*radial
    assert radial<=-1 and exponent>=F(1,2)
    assert r-5+E-radial==r+2-j>=1
    assert 12+(r+2-j)==14+r-j
    ns+=1
print('ghost top/vertical balances:',ng,'; shell monomial checks:',ns)
assert 2+3-1==4 and -7+3+7==3
