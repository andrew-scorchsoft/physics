"""Independent line-space energy check and finite oscillator extraction test."""
import numpy as np
from scipy.integrate import quad
from scipy.special import k0, k1, expit, roots_hermitenorm
from scipy.linalg import expm
from edge import bump, compare


def values(r):
    return np.array([quad(lambda x: bump(x)*k(r-x),-1,1)[0]/np.pi
                     for k in (k0,k1)])


def energy(R):
    def total(u):
        return bump(u)*quad(lambda x:bump(x)*k0(abs(u-x)),-1,1,points=[u])[0]/np.pi
    n2 = quad(total,-1,1)[0]
    def cut(u):
        v,d = values(u)
        z = min(1-1e-9,max(1e-9,R-u))
        missing = expit(1/z-1/(1-z))
        slope = missing*(1-missing)*(1/z**2+1/(1-z)**2)
        return (missing*v)**2 + (slope*v-missing*d)**2
    return sum(quad(cut,l,r)[0] for l,r in [(R-1,R),(R,R+25)])/(2*n2)


def transfer(delta, n=10):
    # Recover oscillator levels 0 and 2 as a qubit, deterministically reset other levels.
    a = np.diag(np.sqrt(np.arange(1,n)),1)
    Q = (a+a.T)/np.sqrt(2)
    P = (a-a.T)/(1j*np.sqrt(2))
    psi = np.eye(n)[[0,2]]/np.sqrt(2)
    def decode(m):
        block=m[:,[0,2],:,:][:,:,:,[0,2]].copy()
        block[:,0,:,0] += np.einsum('ikjk->ij',m)-np.einsum('ikjk->ij',block)
        return block.reshape(4,4)
    ideal = decode(np.einsum('ik,jl->ikjl',psi,psi))
    # Compare explicit two-mode mixing and random momentum kicks.
    U = expm(1j*delta*np.kron(Q,P))
    u = (psi@U[:,::n].T).reshape(2,n,n)
    full = decode(np.einsum('ikb,jlb->ikjl',u,u.conj()))
    summed = np.zeros((4,4),complex)
    x,w = roots_hermitenorm(24)
    for y,prob in zip(x,w/w.sum()):
        v = psi@expm(1j*delta*y*Q/np.sqrt(2)).T
        summed += prob*decode(np.einsum('ik,jl->ikjl',v,v.conj()))
    assert np.linalg.norm(full-summed)<1e-10
    return np.linalg.eigvalsh(full-ideal).__abs__().sum()/2


if __name__ == '__main__':
    for R in [2.5,3,4,5,6,8]:
        occ,e,_=compare(1/256,R)
        aux=energy(R)
        assert abs(aux/e-1)<2e-6
        err=transfer(2*np.sqrt(occ))
        print(R, e, aux, err, err/occ)
