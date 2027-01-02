import kernel
from flint import arb,ctx
ctx.prec=500
for k,N,y in ((3,2,'5'),(3,3,'5'),(4,3,'5'),(4,4,'2'),(2,4,'0.1')):
    print(k,N,y,kernel.C(k,N,arb(y),False).real.str(16,radius=False),kernel.C(k,N,arb(y),True).real.str(16,radius=False),flush=True)
