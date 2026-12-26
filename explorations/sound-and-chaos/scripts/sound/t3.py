from models import *;from ident import cs_ident
import time
for nm,ph in [('n2 cosh(p/r3)',2.),('n3 GN .606',4.8),('n3 Critelli',3.),('n3 g1.4 D3',3.)]:
    M=MOD[nm];a=time.time();o=row(M,ph);b=time.time()
    print(nm,M['s'],o['cs2'],o['vB2'],[cs_ident(M,ph,N=N)['cs2'] for N in (2000,8000)],b-a,time.time()-b)
