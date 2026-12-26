"""Two identical marginal families with different cross-region quantum entanglement."""
import json
import numpy as np
from scipy.optimize import brentq

s = brentq(lambda s: s*np.arctanh(s)-0.5, 0.4, 0.9)
p = (1+s)/2
ket = np.array([np.sqrt(p),0,0,np.sqrt(1-p)])
pure = np.outer(ket,ket)
dephased = np.diag(np.diag(pure))
X = np.array([[0,1],[1,0]]); Z = np.diag([1,-1])
observable=np.kron(X,X)+np.kron(Z,Z)
def marginals(r):
    four=r.reshape(2,2,2,2)
    return np.einsum('abcb->ac',four),np.einsum('abad->bd',four)
def log_negativity(r):
    pt=r.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
    return float(np.log(np.abs(np.linalg.eigvalsh(pt)).sum()))
for ma,mb in zip(marginals(pure),marginals(dephased)):
    np.testing.assert_allclose(ma,mb)
assert np.isclose(log_negativity(pure),np.log1p(np.sqrt(1-s*s)))
print(json.dumps({'s':s,'p':p,'equal_marginals':True,
                  'coherent':{'log_negativity':log_negativity(pure),'XX_plus_ZZ':float(np.trace(pure@observable))},
                  'dephased':{'log_negativity':log_negativity(dephased),'XX_plus_ZZ':float(np.trace(dephased@observable))}},indent=2))
