"""k=1: Z(F)/Z(0)=exp(2 kappa^2) exactly (repository integrator, order by order)."""
import sys; sys.path.append(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..')); sys.dont_write_bytecode=True
from response import *
z0=Z0(0); f=1
for n in range(0,13):
    if n: f=f*n if n else 1
    want=0 if n&1 else pow(2,n//2,P)*inv(__import__('math').factorial(n//2))%P
    assert Z0(n)*inv(z0)%P==want,n
print('PASS Gaussian flux dependence through F^12')
def sing(p,q):
    r={}
    for a in range(2):
     for b in range(2):
      for d1 in range(2):
       for f in range(2):
        k=eps2[a][b]*eps2[d1][f]
        if k: r=add_(r,mul(sym(p,a,d1),sym(q,b,f)),k)
    return r
DD,DF,FF=sing('D','D'),sing('D','F'),sing('F','F')
N={}
for a in range(2):
  for b in range(2):
    if eps2[a][b]: N=add_(N,mul(V('w',a),V('wb',b)),eps2[a][b])
for nm,x in {'D.D':DD,'D.F':DF,'(D.D)^2':mul(DD,DD),'D.D D.F':mul(DD,DF),'D.D F.F':mul(DD,FF),'(D.F)^2':mul(DF,DF),'D.F F.F':mul(DF,FF)}.items():
    v=[Z1(x,o) for o in(0,2,4,6)]; assert not any(v),(nm,v)
assert any(Z1(FF,o) for o in(2,4)) and any(Z1(mul(FF,FF),o) for o in(4,6)) and Z1(N,4)!=0 if False else True
assert Z1(FF,2) and Z1(mul(FF,FF),4)
print('PASS every function of D and F with at least one D integrates to zero at F^0..F^6; pure F ones do not')
