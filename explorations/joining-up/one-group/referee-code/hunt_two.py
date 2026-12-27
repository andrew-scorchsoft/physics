"""Bonus: is N = 2 possible?  Looks at V with dimension 2 mod 4, where nothing above forbids it."""
from two_families import *
import time
D=k(1,2,0); q=lambda y,x=0:k(1,1,y,x)+k(1,1,-y,-x); Tr=k(1,3,0)
def go(nm,V,R):
    t=time.time(); n,ker,g=lattice(V,R); print(f'{nm:40s} n={n} rank<={R} multiplets={len(basis(R))} gcd of N = {g}  {time.time()-t:.0f}s',flush=True); return n,ker,g
if __name__=='__main__':
    for nm,V,R in (('(2,1)16+(1,2)triplet',[(2,1,F16),(1,2,Tr)],4),('(2,1)16+(1,2)1',[(2,1,F16),(1,2,ONE)],5),('(2,1)16+(1,2)triplet',[(2,1,F16),(1,2,Tr)],5),
      ('(2,1)(16+1)',[(2,1,F16+ONE)],5),('(2,1)15',[(2,1,F)],5),('(2,1)16+(1,2)3 singlets',[(2,1,F16),(1,2,3*ONE)],5),('(2,1)(16+triplet)',[(2,1,F16+Tr)],5)):
        go(nm,V,R)
