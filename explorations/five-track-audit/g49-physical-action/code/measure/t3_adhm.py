# sign/duality test: on a solution of E^c=0 the lambda mass matrix must be prop. to 1 in the dotted index
import numpy as np
from scipy.optimize import least_squares
from model import *
rng=np.random.default_rng(3)
sb=np.array([-1j*p for p in pauli]+[np.eye(2)])
et_from_sigma=np.zeros((3,4,4))
for m in range(4):
    for n in range(4):
        S=(sb[m]@sig4[n]-sb[n]@sig4[m])/2
        for c in range(3): et_from_sigma[c,m,n]=(np.trace(S@pauli[c])/2j).real
print('eta from sigma-bar = +etab?',np.allclose(et_from_sigma,etb),' = -etab?',np.allclose(et_from_sigma,-etb),' eta/-eta',np.allclose(et_from_sigma,eta),np.allclose(et_from_sigma,-eta))
for name,es in(('etab',etb),('-etab',-etb),('eta',eta),('-eta',-eta)):
    m=Model(2,etasign=es); sel=np.isclose(m.c,1/16.)
    Q=m.Q[sel]
    nb=m.nb; free=np.r_[0:4*m.nA,m.oW:nb]
    x=np.zeros(nb); fi=np.zeros(len(Q)); fi[0]=1.3; fi[len(Q)//3]=-.7
    f=lambda y:(x.__setitem__(free,y),np.einsum('i,qij,j->q',x,Q,x)-fi)[1]
    sol=least_squares(f,rng.normal(size=len(free)),xtol=1e-15,ftol=1e-15,gtol=1e-15);x[free]=sol.x
    F=np.einsum('i,ijk',x,m.M);nl=8*m.nC;G=(F.conj().T@F)[:nl,:nl].reshape(2,4,m.nC,2,4,m.nC)
    tr=np.einsum('uabvac->ubvc',G)/4
    dev=max(abs(tr[0,:,1]).max(),abs(tr[0,:,0]-tr[1,:,1]).max())
    L=np.array([[np.trace(sum((m.TC[b]@A-A@m.TC[b])@(A@m.TC[c]-m.TC[c]@A) for A in np.einsum('mc,cij->mij',x[:4*m.nA].reshape(4,-1),m.TA))) for c in range(m.nC)] for b in range(m.nC)])
    A=np.einsum('mc,cij->mij',x[:4*m.nA].reshape(4,-1),m.TA);print('   |w|^2=%.3f  |[a,a]|=%.3f'%((x[m.oW:]**2).sum(),max(abs(A[i]@A[j]-A[j]@A[i]).max() for i in range(4) for j in range(4))))
    print(name,'residual E',abs(sol.fun).max(),' lambda mass matrix deviation from 1_2:',dev)
