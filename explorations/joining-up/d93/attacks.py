"""D93. Try to extinguish simultaneous reference tests in finite spin codes."""
from math import comb
import numpy as np

def fidelity_attack(m, ramp):
    # Isometry |x> -> a_w |x,e> + b_w |0,x> with orthogonal erasure flags.
    # Apply to m Bell pairs and trace all except site zero and its helper.
    w = np.arange(m+1)
    a = np.cos(np.pi/2 * np.minimum(w/ramp,1))
    a[w>=ramp] = 0.
    b = np.sqrt(np.maximum(0,1-a*a))
    d=2**(m-1)
    # coefficient array rows: (helper_0, output_0), columns: environment
    mat = np.zeros((4,d+2*d))
    weights = np.array([i.bit_count() for i in range(d)])
    mat[0,:d]=a[weights]
    mat[3,:d]=a[weights+1]
    mat[0,d:2*d]=b[weights]
    mat[2,2*d:]=b[weights+1]
    rho = mat@mat.T/(2*d)
    pt=rho.reshape(2,2,2,2).transpose(2,1,0,3).reshape(4,4)
    neg=-min(np.linalg.eigvalsh(pt)[0],0)
    # sum over spectator count, no partial transposes
    pw=np.array([comb(m-1,j) for j in range(m)])/d
    coh = pw@(a[:-1]*a[1:])/2
    fail = pw@(b[1:]**2)/2
    assert abs(neg-(np.hypot(fail,2*coh)-fail)/2)<2e-14
    return a[1]**2/2,neg

def correlated(r,m):
    # One common flag copies every code qubit or erases every code qubit.
    d=2**m
    psi=np.eye(d).flatten()/np.sqrt(d)
    rho=r*np.outer(psi,psi)+(1-r)*np.kron(np.eye(d)/d,np.diag([1]+[0]*(d-1)))
    pt=rho.reshape(d,d,d,d).transpose(2,1,0,3).reshape(d*d,d*d)
    logneg=np.log2(np.abs(np.linalg.eigvalsh(pt)).sum())
    pair=np.einsum('iaxbjakb->ixjk',rho.reshape(2,d//2,2,d//2,2,d//2,2,d//2))
    return -np.linalg.eigvalsh(pair.transpose(2,1,0,3).reshape(4,4))[0], logneg

if __name__=='__main__':
    for m in [4,8,12,16,20]:
        print('smooth',m,*fidelity_attack(m,np.sqrt(m)))
    for m in range(1,6):
        print('shared',m,*correlated(.3,m))
