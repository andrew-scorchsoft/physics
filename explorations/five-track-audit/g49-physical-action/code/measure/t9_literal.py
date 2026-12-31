# large-separation behaviour of the centred integrand with the literal -2i Yukawa phase vs the SUSY phase
import numpy as np
from model import *
rng=np.random.default_rng(2)
base=rng.normal(size=44)*.6; off=[3*i+j for i in range(4) for j in(1,2)]+[12+4*i+j for i in range(6) for j in(2,3)]
Y=rng.normal(size=(600,44))
for name,y4 in(('SUSY phase',1j),('literal -2i',1)):
    m=Model(2,y4=y4)
    for lab,ix in(('a-separation',0),('chi-separation',13)):
        o=[i for i in off if i not in((1,2) if ix==0 else (14,15))]; prev=None;out=[]
        for r in(16,32,64,128):
            v=[]
            for y in Y:
                x=base.copy();x[off]=0;x[o]=y[o]/r;x[ix]=r
                if ix==13: x[12]=r; x[[36+0,36+1,36+4,36+5]]/=2*r  # chi=diag(2r,0)/sqrt2: w of the far instanton ~1/r
                v.append(pf(np.einsum('i,ijk',x,m.M)))
            wa=r**-16.*abs(np.array(v)).mean()
            if prev: out.append(round(float(np.log2(wa/prev)),2))
            prev=wa
        print(name,lab,'local power of r^-16 <|Pf|>:',out)
