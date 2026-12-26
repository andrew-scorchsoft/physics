"""AdS4 rescaled Weyl tensor, travelling polarisations and reflected kernels.

Python 3, NumPy, SciPy. Regenerates helicity.csv. Synthetic complex modes
exp(i k.x - i omega t), positive omega, signature -+++, epsilon_xyz=1.
Rows compare full tensors and positive-frequency integrands, before
integrating over momenta. The causal support argument is distributional.
"""
import csv
from pathlib import Path

import numpy as np
from scipy.special import spherical_jn

A = 16*np.pi*.017/1.3**2
ETA = np.diag([-1.,1.,1.,1.])
Z = np.array([0.,0.,1.])
R = np.diag([1.,1.,-1.])
EPS = np.cross(np.eye(3)[:,None,:],np.eye(3)[None,:,:])
SIGNS = (1,-1)
# Columns k, p, first depth, second depth. k is signed in the local frame.
CASES = [(1.2,.85,.29,.83), (2.7,2.3,.71,.42), (3.1,4.2,1.33,.67)]


def fg_fields(k,p,x,y,z,tt,ty):
    """Construct both full tensors directly from an FG metric.

    x and y are spatial unit vectors. Conservation and tracelessness fix
    the stress from T_tt and T_ty. The final index z is the AdS direction.
    """
    omega = np.hypot(k,p)
    T = np.zeros((4,4),complex)
    T[0,0] = tt
    T[0,1:] = T[1:,0] = -omega*tt*x/k+ty*y
    T[1:,1:] = (tt*(omega**2*np.outer(x,x)-p**2*np.outer(y,y))/k**2
                -omega*ty*(np.outer(x,y)+np.outer(y,x))/k)
    wave = 1j*np.r_[-omega,k*x]
    ez = np.r_[0.,Z]
    u = p*z
    K = A*z*z*spherical_jn(1,u)/p
    Kz, Kzz = A*z*np.sin(u)/p, A*(np.sin(u)/p+z*np.cos(u))
    H = (K*np.outer(wave,wave)+Kzz*np.outer(ez,ez)
         +Kz*(np.outer(wave,ez)+np.outer(ez,wave)))
    riem = (np.einsum('ad,bc->abcd',T,H)+np.einsum('bc,ad->abcd',T,H)
            -np.einsum('ac,bd->abcd',T,H)-np.einsum('bd,ac->abcd',T,H))/2
    ric = np.einsum('ac,abcd->bd',ETA,riem)
    S = (ric-ETA*np.trace(ETA@ric)/6)/2
    part = np.einsum('ac,bd->abcd',ETA,S)
    C = riem-part+part.swapaxes(0,1)+part.swapaxes(2,3)-part.transpose(1,0,3,2)
    E = C[1:,0,1:,0]/z
    B = np.einsum('ikl,klj->ij',EPS,C[1:,1:,1:,0])/(2*z)
    return np.array([E,B])


def travelling(k,p,x,y,tt,ty):
    """Return coefficients of exp(+ipz) and exp(-ipz), stripping the phase."""
    omega = np.hypot(k,p)
    fields = []
    for sign in SIGNS:
        n = (k*x+sign*p*Z)/omega
        e = (sign*p*x-k*Z)/omega
        plus = np.outer(e,e)-np.outer(y,y)
        cross = np.outer(e,y)+np.outer(y,e)
        N = A*tt/(2*k**2)
        D = -sign*A*ty/(2*k*p)  # -i sin(pz) = (exp(-ipz)-exp(ipz))/2
        E = -omega**2/2*(N*plus+D*cross)
        B = np.cross(n,E.T).T
        fields.append(np.array([E,B]))
    return np.array(fields)


def polynomial(q,omega):
    """Order of axes is X,i,j,Y,k,l for X,Y in (electric, magnetic)."""
    D = omega**2*np.eye(3)-np.outer(q,q)
    J = omega*np.einsum('ibk,b->ik',EPS,q)
    def block(M):
        return (np.einsum('ik,jl->ijkl',M,D)+np.einsum('il,jk->ijkl',M,D)
                -np.einsum('ij,kl->ijkl',M,D))
    EE, BE = block(D), block(J)
    return np.array([[EE,BE.transpose(2,3,0,1)],[BE,EE]]).transpose(0,2,3,1,4,5)


def image_kernel(k,p,x,z,w):
    """Positive-frequency direct and image densities per dp d^2k/(2 pi)^2."""
    omega = np.hypot(k,p)
    total = 0.
    for sign in SIGNS:
        q = k*x+sign*p*Z
        K = polynomial(q,omega)
        np.testing.assert_allclose(K,polynomial(-q,-omega),atol=1e-13)
        image = (K@R)   # reflect the second Y tensor index
        image = R@image  # and the first
        image[:,:,:,1] *= -1
        total += (K*np.exp(1j*sign*p*(z-w))+image*np.exp(1j*sign*p*(z+w)))
    return A*total/(16*np.pi*omega)


def spectral_kernel(k,p,x,y,z,w):
    """Independent CFT densities per d omega, converted to dp."""
    rho = [k**4/(np.pi*A*p), k**2*p/(np.pi*A)]
    total = 0.
    for (tt,ty),weight in zip(((1.,0.),(0.,1.)),rho):
        one = fg_fields(k,p,x,y,z,tt,ty)
        two = fg_fields(k,p,x,y,w,tt,ty)
        total += weight*np.tensordot(one,two.conj(),axes=0)
    return total*p/np.hypot(k,p)


def check(k,p,z,w,angle):
    x = np.array([np.cos(angle),np.sin(angle),0.])
    y = np.cross(Z,x)
    errors = []
    for tt,ty in ((1.,0.),(0.,1.),(.7+.2j,-.6+.3j)):
        fields = travelling(k,p,x,y,tt,ty)
        actual = fg_fields(k,p,x,y,z,tt,ty)
        predicted = np.einsum('s,saij->aij',np.exp(1j*p*z*np.array(SIGNS)),fields)
        reflected = R@fields[0]@R
        reflected[1] *= -1
        errors.append([*np.max(abs(predicted-actual),axis=(1,2)),
                       np.max(abs(fields[1]-reflected))])
    kernel = image_kernel(k,p,x,z,w)
    err = abs(kernel-spectral_kernel(k,p,x,y,z,w))
    blocks = err.max(axis=(1,2,4,5))
    residuals = np.r_[np.max(errors,axis=0),blocks.flatten()]
    np.testing.assert_allclose(residuals,0.,atol=2e-12)
    return [k,p,z,w,angle,*residuals]


if __name__ == '__main__':
    rows = [check(s*k,p,z,w,a) for k,p,z,w in CASES for s in SIGNS for a in (0.,.63)]
    names = ('k','p','z','w','angle','E_error','B_error','reflection_error',
             'EE_error','EB_error','BE_error','BB_error')
    with Path(__file__).with_suffix('.csv').open('w',newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow(names)
        writer.writerows([f'{v:.14g}' for v in row] for row in rows)
    for label,error in zip(names[5:],np.max(np.array(rows)[:,5:],axis=0)):
        print(f'{label} maximum = {error:.6g}')
