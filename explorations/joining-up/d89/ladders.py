"""Search phase-covariant qubit-to-Fock channels. No CVX solver needed."""
import numpy as np
from scipy.optimize import minimize

def test(x, step, pair):
    # |j> and |j+step> coupled. j means j particles in each mode for distinct pairs.
    p,q,z = np.split(x,3)
    p = p*p/np.dot(p,p)
    q = q*q/np.dot(q,q)
    j = np.arange(len(q))
    y = (j if pair else np.sqrt(j*(j-1)) if step==2 else np.sqrt(j))
    a = np.sqrt(p[:-step]*q[step:])*np.cos(z[:-step])
    b,c = p[step:],q[:-step]
    neg = np.maximum(0,np.hypot(b-c,2*a)-b-c).sum()/4
    r = a@y[step:]
    heat = q@j if pair or step==2 else 0
    n = p@j
    factor = 1+heat
    return np.array([r*r/((n+2*neg)*factor+1e-20),r,n,heat,neg])

def check(x, step, pair):
    p,q,z=np.split(x,3)
    p=p*p/np.dot(p,p)
    q=q*q/np.dot(q,q)
    R=np.diag(np.sqrt(p[:-step]*q[step:])*np.cos(z[:-step]),-step)
    out=np.block([[np.diag(p),R.T],[R,np.diag(q)]])/2
    assert np.linalg.eigvalsh(out).min()>-1e-11
    pt=out.reshape(2,len(p),2,len(p)).transpose(2,1,0,3).reshape(out.shape)
    neg=-np.minimum(0,np.linalg.eigvalsh(pt)).sum()
    A=np.diag(np.sqrt(np.arange(1,len(p))),1)
    Y=np.diag(np.arange(1,len(p)),1) if pair else np.linalg.matrix_power(A,step)
    np.testing.assert_allclose(test(x,step,pair)[[1,4]], [np.trace(Y@R),neg],atol=1e-11)

if __name__=="__main__":
    rng=np.random.default_rng(8811)
    for step,pair in [(1,False),(1,True),(2,False)]:
        best=-1
        for trial in range(12):
            x=rng.normal(size=18)
            res=minimize(lambda v:-test(v,step,pair)[0],x,method='L-BFGS-B',
                         options=dict(maxiter=110))
            if -res.fun>best:
                best=-res.fun
                check(res.x,step,pair)
                values=test(res.x,step,pair)
        print(step,pair,values)
