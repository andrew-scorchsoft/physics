# nearest zeros of g continued through the cut (second sheet) set the ringing of G at intermediate times
import numpy as np
from flint import acb,arb
from certify import Op,pi,s6
from family import solve
for L,f in ((3,{}),(5,{4:230,5:-80})):
    b,a=solve(L,f); O=Op(b,a); found=set()
    def val(Z):   # sheet reached by crossing the cut from above: arg Z in (pi, 2pi)
        lz=acb((-Z).log().real,(-Z).log().imag+arb.pi()); g=-s6*Z; d=acb(-s6); p=Z
        for k in range(2,160):
            c=lz*O.lam[k]+O.mu[k]; d+=p*(c*k+O.lam[k]); p=p*Z; g+=p*c
        return g,d
    for x in range(-90,0,6):
        for y in range(-60,1,6):
            Z=acb(x,y-.5)
            for _ in range(40):
                g,d=val(Z); st=(g/d).mid(); s=abs(complex(st)); st=st*min(1,3/s) if s>0 else st; Z=(Z-st).mid()
                if s<1e-12 or abs(complex(Z))>200: break
            z=complex(Z)
            if s<1e-10 and z.imag<0 and abs(z)>.1: found.add((round(z.real,3),round(z.imag,3)))
    print("L",L,[(z,"decay rate %.3f"%(-(complex(*z)**.5*(1)).real if 0 else abs((complex(*z)**.5).real))) for z in sorted(found,key=lambda z:abs((complex(*z)**.5).real))[:5]])
