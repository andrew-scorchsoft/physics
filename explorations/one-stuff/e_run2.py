"""Part 2: equal background energy AND equal probe energy, different Hamiltonian.  Run: OMP_NUM_THREADS=1 python3 e_run2.py"""
import numpy as np
from e_growth import *
KINDS=('SYK4','MIX','COM4','SYK2'); ND=10
rngs=lambda k:[Sys(H_model(k,np.random.default_rng(200+i))) for i in range(ND)]
S={k:rngs(k) for k in KINDS}
def curve(k,x):
    o=[]
    for s in S[k]:
        s.th(x)
        for j in(0,6,11):
            A=s.probe(chi[j],0,-1);a,_,b=s.S012(A,-1);o.append([s.Eb-s.e[0],s.eps(A),a,b])
    o=np.array(o);m=o.mean(0);bs=[o[np.random.default_rng(i).integers(0,len(o),len(o))].mean(0) for i in range(200)]
    return m[0],m[1],m[3]/m[2],np.std([b[3]/b[2] for b in bs])
print("Part 2. scale J and beta tuned so E-Egs = 1.00 and probe energy eps = 1.50 for every model")
for k in KINDS:
    f=lambda x:(lambda c:c[0]/c[1]-1/1.5)(curve(k,x))
    x=brentq(f,0.3,3,xtol=1e-3); U,e,p,dp=curve(k,x);J=1.5/e
    print(f"{k}: J={J:.3f} beta={x/J:.3f}  E-Egs={U*J:.3f} eps={e*J:.3f}  pull S''(0)/S(0) = {p*J*J:.2f} +- {dp*J*J:.2f}",flush=True)
