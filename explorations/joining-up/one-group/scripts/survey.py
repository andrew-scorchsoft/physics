"""Survey: smallest number of families for many choices of V with only half-integer spin.
   python survey.py 5     (rank up to 5; about two minutes)
"""
import sys
from lattice import *
FIVE=k('3',1,-2)+k('1',2,3); TEN=k('3',2,1)+k('3b',1,-4)+k('1',1,6)
def q(y): return k('1',1,y)+k('1',1,-y)
P4=k('3',1,1)+k('1',1,-3); DW=k('1',2,0); R2=q(3)
PSL=k('3',2,1)+k('1',2,-3); PSR=k('3b',1,-4)+k('3b',1,2)+k('1',1,6)+ONE
B5=dualK(FIVE)
T={
'(2,1)16':[(2,1,F16)], '(2,1)15':[(2,1,F15)], '(2,1)(16+1)':[(2,1,F16+ONE)], '(2,1)(16+2)':[(2,1,F16+2*ONE)],
'(2,1)16+(1,2)1':[(2,1,F16),(1,2,ONE)], '(2,1)(16+1)+(1,2)1':[(2,1,F16+ONE),(1,2,ONE)], '(2,1)2x16':[(2,1,2*F16)], '(2,1)3x16':[(2,1,3*F16)],
'(2,1)(4,2,1)+(1,2)(4,1,2)':[(2,1,PSL),(1,2,dualK(PSR))],
'(2,1)10+(1,2)5':[(2,1,TEN),(1,2,FIVE)],
'(2,1)(10+1)+(1,2)5':[(2,1,TEN+ONE),(1,2,FIVE)],
'(2,1)(16+5+5b)':[(2,1,F16+FIVE+B5)],
'(2,1)(16+2w)':[(2,1,F16+DW)],
'(2,1)16+(1,2)2w':[(2,1,F16),(1,2,DW)],
'(2,1)15+(4,1)1':[(2,1,F15),(4,1,ONE)],
'(2,1)16+(3,2)1':[(2,1,F16),(3,2,ONE)],
# charges outside the family lattice (index even): 6Y = 3 singlets, 6Y=3/2 needs rescaling so use 3 only
'(2,1)(16+charges 1/2)':[(2,1,F16+R2)],
'(2,1)16+(1,2)(charges 1/2)':[(2,1,F16),(1,2,R2)],
'(2,1)(15+1)+(1,2)(charges 1/6)':[(2,1,F16),(1,2,q(1))],
'(2,1)(15+charges 1/2)+(1,2)2w':[(2,1,F15+R2),(1,2,DW)],
'(2,1)(16+1)+(1,2)(2w+charges 1/2)':[(2,1,F16+ONE),(1,2,R2+DW)],
}
if __name__=='__main__':
    top=int(sys.argv[1]) if len(sys.argv)>1 else 3
    for nm,V in T.items():
        n,cnt,r,g=minimal(V,range(1,top+1,2),seeds=(1,))
        n,cnt,r,g0=minimal(V,range(1,top+1,2),seeds=(1,),use_anom=False)
        print(f'{nm:42s} n={n:3d}  multiplets={cnt:4d}  smallest N: anomaly-free {g:6d}   ignoring the anomaly {g0}',flush=True)
    # SL(64,R): V equals its own conjugate, so real multiplets are counted twice above and N halves
    n,cnt,r,g=minimal([(2,1,F16),(1,2,dualK(F16))],range(1,top+1,2),seeds=(1,))
    print(f'SL(64,R), (2,1)16+(1,2)16bar: smallest N = {g//2}')
