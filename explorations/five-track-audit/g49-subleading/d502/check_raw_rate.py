"""The raw charge rate of a spectator string is not an invariant (found by the loophole referee, repeated here in the main engine).
K = c z* zbar* changes only the spectator sector, so the active action is untouched, yet it moves the coefficient of c z z* by chi^2 and D.
It is a trivial (equation-of-motion) symmetry of the spectator. The gauge period must therefore be read modulo such symmetries."""
import sys; sys.argv=sys.argv[:1]
from check_spectator import *
import response as rs
want={('*','z'),('*','zb'),('c',)}
Ks=[x for c in sp_contents(12,-1) if {s for s,k in c}==want for x in invariants(c)]
assert len(Ks)==1; dK=dd(Ks[0])
i0=fi[('*','z',0)]; ic=fi[('c',)]; iz=bi[('z',0)]
rate={}
for (b,f),c in dK.items():
    if f==(1<<i0|1<<ic) and b[iz]==1:
        bb=list(b); bb[iz]=0; rate[(tuple(bb),0)]=c
def show(k): return " ".join(str(B[i])+("^%d"%e if e>1 else "") for i,e in enumerate(k[0]) if e)
for k,v in rate.items(): print("rate on z:",rat(v) if 'rat' in globals() else rs.rat(v),show(k))
scal_={k:v for k,v in rate.items() if all(B[i][0]=='X' for i,e in enumerate(k[0]) if e)}; assert scal_
vals=[rs.finish(rs.expO(scal_),o,0)*rs.inv(rs.Z0(o))%P for o in (0,2,4)]
print("average of its chi^2 part at F^0, F^2, F^4, relative to leading:",[rs.rat(v) for v in vals]); assert vals[2]
v=[x*inv(vals[0])%P for x in vals]; assert v[1]==2*inv(3)%P and v[2]==8*inv(15)%P
print("PASS ratios 1 : 2/3 : 8/15, as the referee found (3/2 : 1 : 4/5). So two spectators could disagree if raw rates were used")
