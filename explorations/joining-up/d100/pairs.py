"""Verify surviving-particle decoder and analytic worst trace distance on finite pair codes."""
import numpy as np
from scipy.optimize import minimize_scalar

def trial(q,b):
    # Interior, exterior, probe and input qubit
    code=np.zeros((3,3,2,2),complex)
    code[0,0,0,0]=1
    code[2,0,0,1]=np.sqrt(1-q)
    code[1,1,0,1]=np.sqrt(q-b)
    code[0,2,0,1]=np.sqrt(b)
    a=code.transpose(0,2,1,3).reshape(6,3,2)
    a=a[[0,4,3,2,1,5]].reshape(3,2,3,2)
    v=a.transpose(0,2,1,3).reshape(9,2,2)
    def dist(t,overlap):
        psi=np.array([[np.sqrt(1-t),0],[np.sqrt(t)*overlap,np.sqrt(t*(1-abs(overlap)**2))]])
        output=(v@psi).reshape(9,4)
        diff=output.T@output.conj()-np.outer(psi,psi.conj())
        return abs(np.linalg.eigvalsh(diff)).sum()/2
    c=1-np.sqrt(1-q)
    exact=b if b>=c else c*c/(2*c-b)
    opt=minimize_scalar(lambda t:-dist(t,0),bounds=(0,1),method='bounded',options={'xatol':1e-12})
    value=max(-opt.fun,dist(1,0))
    assert abs(value-exact)<1e-10
    rng=np.random.default_rng(471)
    for t,r,phi in rng.random((120,3)):
        assert dist(t,r*np.exp(2j*np.pi*phi))<=exact+1e-10
    return value

if __name__=='__main__':
    for q in [.6,.1,.01,.001,.0001]:
        print(q,*[trial(q,b)/q for b in (0,q/4,q/2,q)])
