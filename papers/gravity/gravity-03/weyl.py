"""Linear AdS4 modes at nonzero momentum and the entropy of a tilted disc.

Python 3, NumPy, SciPy. Run this file to regenerate weyl.csv beside it.
Use coordinates (t,x,y,z), signature -+++, exp(ikx-i omega t), omega>0.
We compare complex Fourier amplitudes. Take real parts for physical waves.
The numbers are synthetic. No output of the variational solver is used.
"""
import csv
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import jn_zeros, jv, spherical_jn

ETA = np.diag([-1., 1., 1., 1.])
L, G = 1.3, .017
A = 16*np.pi*G/L**2
# |k|, radial wavenumber, depth, radius, plus and cross stress in rest frame
CASES = [(1.2, .85, .29, .6, .8+.1j, 0.),
         (2.7, 2.3, .71, .9, 0., -.4+.2j),
         (3.1, 4.2, 1.33, 1.3, -.35+.3j, .6-.1j)]
RAPIDITY = .4
ZERO = jn_zeros(2, 1)[0]


def stress(k, u, plus, cross):
    """Covariant TT tensor boosted from the rest frame in the x direction."""
    w = np.hypot(k, u)
    e = np.array([-k/u, w/u, 0., 0.])
    y = np.array([0., 0., 1., 0.])
    T = plus*(np.outer(e,e)-np.outer(y,y)) + cross*(np.outer(e,y)+np.outer(y,e))
    np.testing.assert_allclose(np.array([w,k,0.,0.])@T, 0., atol=2e-14)
    np.testing.assert_allclose(np.trace(ETA@T), 0., atol=2e-14)
    np.testing.assert_allclose(np.sum(T.conj()*(ETA@T@ETA)), 2*(abs(plus)**2+abs(cross)**2))
    return T


def fg_profile(z, u):
    """Coefficient of T in the conformally rescaled metric perturbation."""
    return A*z**2*spherical_jn(1,u*z)/u


def weyl(k, u, z, T):
    """Linear Riemann and Weyl from the Hessian of the rescaled metric.

    No use of the simplified component formulas for TT solutions.
    For g=(L/z)^2 gbar, the conformal Ricci identity gives the physical
    linearised Einstein residual delta(Ric+3g/L^2) below in radial gauge.
    """
    wave = 1j*np.array([-np.hypot(k,u), k, 0., 0.])
    radial = np.array([0., 0., 0., 1.])
    K = fg_profile(z,u)
    Kz = A*z*np.sin(u*z)/u
    Kzz = A*(np.sin(u*z)/u + z*np.cos(u*z))
    dK = K*wave + Kz*radial
    ddK = (K*np.outer(wave,wave) + Kzz*np.outer(radial,radial)
           + Kz*(np.outer(wave,radial)+np.outer(radial,wave)))
    # D_abcd = partial_b partial_c h_ad. Antisymmetrise both pairs.
    D = np.einsum('bc,ad->abcd', ddK, T)
    D = D-D.swapaxes(0,1)
    riem = (D-D.swapaxes(2,3))/2
    ric = np.einsum('ac,abcd->bd', ETA, riem)
    gamma_z = (np.outer(dK,T[3])+np.outer(T[3],dK)-dK[3]*T)/2
    residual = ric-(2*gamma_z+ETA*np.trace(ETA@gamma_z))/z
    schouten = (ric-ETA*np.trace(ETA@ric)/6)/2
    P = np.einsum('ac,bd->abcd', ETA, schouten)
    P = P-P.swapaxes(0,1)
    C = riem-P+P.swapaxes(2,3)
    np.testing.assert_allclose(np.einsum('ac,abcd->bd', ETA, C), 0., atol=2e-13)
    factor = (z/L)**2  # physical orthonormal E_zz and B_zz
    E, B = factor*C[3,0,3,0], factor*C[1,2,3,0]
    scale = 2*L**2/(k*k*z**3)
    return np.max(abs(residual)), -scale*E, scale*B


# Radial quadrature on w=z/R and periodic angular quadrature.
W, GW = leggauss(48)
W, GW = (W[:,None]+1)/2, GW[:,None]/2
PHI = 2*np.pi*np.arange(128)[None,:]/128
COS, SIN = np.cos(PHI), np.sin(PHI)


def hrt(k, u, R, T, s):
    """First area variation / 4G, and its rapidity derivative, at fixed R.

    The hemisphere at rapidity s has boundary coordinates
    (t,x,y)=(Y sinh s, X, Y cosh s). Its two tangents project onto
    w*a and b. The first embedding variation drops out by extremality.
    """
    omega = np.hypot(k,u)
    X, Y = R*np.sqrt(1-W**2)*COS, R*np.sqrt(1-W**2)*SIN
    ch, sh = np.cosh(s), np.sinh(s)
    ex = np.array([0.,1.,0.,0.])
    ey = np.array([sh,0.,ch,0.])
    dey = np.array([ch,0.,sh,0.])
    a, b = COS[...,None]*ex+SIN[...,None]*ey, -SIN[...,None]*ex+COS[...,None]*ey
    da, db = SIN[...,None]*dey, COS[...,None]*dey

    def pair(v, w):
        return np.einsum('...i,ij,...j->...', v,T,w)

    trace = W**2*pair(a,a)+pair(b,b)
    dtrace = 2*(W**2*pair(a,da)+pair(b,db))
    phase = np.exp(1j*(k*X-omega*sh*Y))
    measure = L**2/(8*G)*(2*np.pi/PHI.size)*GW*fg_profile(R*W,u)*phase/W**2
    return np.sum(measure*trace), np.sum(measure*(dtrace-1j*omega*ch*Y*trace))


def modular(k, u, R, T, s):
    """Analytic boundary integral at finite rapidity, centred at the origin."""
    n = np.array([np.cosh(s),0.,np.sinh(s),0.])
    q = np.hypot(k, np.hypot(k,u)*np.sinh(s))
    return 4*np.pi**2*R*jv(2,q*R)/q**2*(n@T@n)


def checks(k, u, z, R, plus, cross):
    T = stress(k, u, plus, cross)
    residual, N, D = weyl(k, u, z, T)
    target_N = A*T[0,0]*np.cos(u*z)/k**2
    target_D = -1j*A*T[0,2]*np.sin(u*z)/(k*u)
    norm = np.pi**2*R**3/2
    rest, slope = hrt(k,u,R,T,0.)
    factor = 4*np.pi**2*R*jv(2,k*R)/k**2
    tilted = hrt(k,u,R,T,RAPIDITY)[0]
    errors = [residual,abs(N-target_N),abs(D-target_D),
              abs(rest-factor*T[0,0])/norm, abs(slope-2*factor*T[0,2])/norm,
              abs(tilted-modular(k,u,R,T,RAPIDITY))/norm]
    np.testing.assert_allclose(errors, 0., atol=3e-12)
    if np.isclose(abs(k)*R,ZERO):
        np.testing.assert_allclose(np.array([rest,slope])/norm, 0., atol=3e-12)
    return [k,u,z,R,N.real,N.imag,D.real,D.imag,*errors]


def main():
    rows = [checks(sign*k,u,z,r,plus,cross)
            for k,u,z,R,plus,cross in CASES
            for sign in (1,-1) for r in (R,ZERO/k)]
    names = ('k','u','z','R','N_real','N_imag','D_real','D_imag',
             'einstein_residual','N_abs_error','D_abs_error',
             'disc_rest_scaled_error','disc_slope_scaled_error','disc_tilt_scaled_error')
    with Path(__file__).with_suffix('.csv').open('w',newline='') as file:
        writer = csv.writer(file,lineterminator='\n')
        writer.writerow(names)
        writer.writerows([f'{x:.14g}' for x in row] for row in rows)
    for name, val in zip(names[-6:],np.max(np.array(rows)[:,-6:],axis=0)):
        print(f'{name} maximum = {val:.6g}')


if __name__ == '__main__':
    main()
