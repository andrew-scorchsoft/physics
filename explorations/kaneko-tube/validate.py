"""Independent small dense inverses, exact tests and optional public code comparison."""
import ctypes as ct
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
import sys
import numpy as np
import simulate as sim


def exact():
    for a,normal in zip(sim.A.T,sim.F):
        coeff = [Q(str(t)) for t in a]
        f = 3*sum(x*sum(Q(1,j) for j in range(1,k+1)) for k,x in enumerate(coeff))
        assert float(f) == normal
        eps = Q(3,100)
        u = eps/f
        v = eps*(coeff[0]*(1-eps)+eps*coeff[1])/f
        assert v+u*u+(1-u)*u == v+u and u*u > 0
        print('F0, direct 3-chain, naive excess',f,v+u,u*u)


def reference(p,eps):
    # Include a virtual tip. It has value zero for both layers.
    p = np.vstack([[0.]*4,p])
    d = p[:,None]-p[None,:]
    time = d[:,:,0]
    tau2 = time*time-np.sum(d[:,:,1:]**2,axis=2)
    causal = (time>0)&(tau2>0)
    count = causal.astype(int)@causal
    V = np.pi/24*tau2**2
    out = np.zeros((len(p),3,2,3))
    for k,a in enumerate(sim.A.T):
        e = eps/sim.F[k]
        table = np.array([e*sum(ak*comb(n,j)*eps**j*(1-eps)**(n-j)
                           for j,ak in enumerate(a) if j<=n) for n in range(len(p))])
        for rule,x in enumerate((None,(np.floor(V/.01)+.5)*.01,V)):
            if x is None:
                w = table[count]
            else:
                w = e*np.exp(-x)*sum(ak*x**j/factorial(j) for j,ak in enumerate(a))
                if rule==1:
                    w[V>=60] = 0
            mat = np.eye(len(p))-w*causal
            j = np.zeros((len(p),3))
            j[0,2] = 1
            for src,t in enumerate((1,.7)):
                layer = (p[:,0]<t)&(p[:,0]>0)
                j[layer,src] = mat[layer][:,layer].sum(1)
            out[:,rule,k] = np.linalg.solve(mat,j)
    return out[1:]


def public(lib,p,eps):
    # Optional independent check with the original author's extracted code.
    sys.path.insert(0,str(Path(lib).resolve()))
    import retard
    n = len(p)
    w,v,f = retard.tables(eps,n+1)
    a,b = np.zeros((2,n,3))
    retard.lib.retard(n,p,1.,3,w,n+1,f,v,6000,.01,a,b)
    return np.stack((a[:,1:],b[:,1:]),axis=1)


if __name__=='__main__':
    so = sys.argv[1]
    exact()
    for seed,eps,nk in [(1201,.03,8),(1202,.1,31),(1203,.05,26)]:
        p = sim.points(nk,eps,seed)
        x = sim.solve(so,p,eps,4)
        # Remove all links at fixed positions. Beyond each prescribed layer
        # this evolution and the propagated point must be identically zero.
        isolated = sim.solve(so,p,0.,2)
        expected = np.zeros_like(x)
        for col,cut in enumerate((1,.7)):
            expected[p[:,0]<cut,:,:,col] = 1.
        np.testing.assert_array_equal(isolated,expected)
        y = reference(p,eps)
        print('inverse',len(p),abs(x-y).max())
        np.testing.assert_allclose(x,y,rtol=2e-8,atol=2e-8)
        subset = (p[:,0]+np.linalg.norm(p[:,1:],axis=1)<sim.height(.65*nk))
        np.testing.assert_array_equal(sim.solve(so,p[subset],eps,1),x[subset])
        if len(sys.argv)>2:
            z = public(sys.argv[2],p,eps)
            print('released C',abs(x[:,:2,:,0]-z).max())
            np.testing.assert_allclose(x[:,:2,:,0],z,rtol=2e-8,atol=2e-8)
    print('passed')
