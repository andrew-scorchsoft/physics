"""Short-duration homogeneous T_xy cost from a vacuum-subtracted spectrum.

Run python shorttime.py with NumPy and SciPy. Regenerates shorttime.csv.
The optimisation uses no metric or sum-rule data, only the positive-frequency
spectra. Its Einstein input is generated from the ingoing gravitational wave.
The independent comparison uses a static background integral. The Dirac
test computes the collisionless and the full equilibrium cost separately.

B0 = omega^3/(pi A), A=48/(pi^2 C_T). For a unit stress record on (-Z,Z)
write R for the quadratic relative entropy per unit area, including beta.
The stable quantity calculated is J(Z)=A beta/(2 R) - 3/Z^3.
Its small Z limit divided by A*epsilon is the shear moment in units of the
energy density. Frequency integration is numerical, not a rigorous bound.
"""
import csv
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.special import expit, spherical_jn, zeta

T = 3/(4*np.pi)  # same temperature for both tests; u_h=1 for the brane


def einstein_delta(omega):
    """Return pi A (B_T-B_0)/omega for the planar Einstein black brane.

    u'=f=1-u^3. For the regular shear partner potential b''/b=-3uf
    let phi_in=exp(i omega z)F(u); (f F_u)_u+2i omega F_u+3u F=0.
    Horizon series F=sum c_n(1-u)^n, c_0=1. At the boundary F(0)=sum c_n.
    The horizon flux gives pi A B_T/omega=omega^2 / |F(0)|^2.
    """
    w = np.asarray(omega,dtype=np.longdouble)
    iw2 = 2j*w
    prev = -3/(3-iw2)
    total = -iw2/(3-iw2)  # c0 + c1 without cancellation at low frequency
    current = 3*total/(2*(6-iw2))
    total += current
    for n in range(2,112):
        nxt = ((3*n*(n+1)-3)*current+(4-n*n)*prev)/((n+1)*(3*(n+1)-iw2))
        prev,current = current,nxt
        total += current
    assert np.max(abs(current)) < 1e-20
    return np.asarray(w*w*(1/abs(total)**2-1),dtype=float)


def dirac_data():
    """One two-component massless Dirac field, no chemical potential.

    The stress vertex is (p_x sigma_y+p_y sigma_x)/2. Compute its angular
    averages in the single-particle energy basis at p=1. Pair creation has
    a positive-frequency delta(omega-2p); the diagonal occupations instead
    contribute to the exactly static thermal susceptibility.
    """
    sx = np.array([[0,1],[1,0]])
    sy = np.array([[0,-1j],[1j,0]])
    terms = []
    for phi in 2*np.pi*np.arange(64)/64:
        x,y = np.cos(phi),np.sin(phi)
        _,basis = np.linalg.eigh(x*sx+y*sy)
        terms.append(abs(basis.conj().T@((x*sy+y*sx)/2)@basis)**2)
    vertex = np.mean(terms,axis=0)
    # p dp/(2pi) times p^2 times delta(omega-2p) gives omega^3/(32pi)
    A = 32/vertex[0,1]
    integ = lambda g: quad(g,0,np.inf,epsabs=1e-13,epsrel=1e-13)[0]
    epsilon = T**3/np.pi*integ(lambda p:p*p*expit(-p))
    beta_D = T**3*np.trace(vertex)/(2*np.pi)*integ(
        lambda p:p**3*expit(-p)*expit(p))
    np.testing.assert_allclose([A,epsilon,beta_D],
                               [256,3*zeta(3)*T**3/(2*np.pi),3*epsilon/8],rtol=2e-13)
    return A*epsilon,A*beta_D


def sample(cut,order):
    # Composite Gauss nodes. No nodes at zero. The leading vacuum term is
    # treated analytically, so only the subtracted integrands are truncated.
    x,w = leggauss(order)
    omega = (np.arange(cut)[:,None]+(x+1)/2).ravel()
    weight = np.tile(w/np.pi,cut)
    einstein = weight*einstein_delta(omega)
    # 1-2n_F(omega/2) multiplies the vacuum pair spectrum.
    fermion = -2*weight*omega**2*expit(-omega/(2*T))
    return omega,einstein,fermion


def optimise(omega,weights,Z,terms):
    """Minimise A beta K for h(t)=g(t/Z)/Z, integral g=1.

    Only even g are needed. Use g_0=3(1-s²)/4 and the zero-mean functions
    P_n-P_{n+2}, n=2,4,..., from Legendre polynomials. Their derivatives
    are -(2n+3)P_{n+1}, orthogonal to one another and to g_0'. The Fourier
    transforms are real. Eliminate unconstrained coefficients by Schur
    complement, leaving the vacuum minimum 3/Z^3 separate throughout.
    """
    x = omega*Z
    n = 2*np.arange(terms)
    U = np.array([2*(-1)**(j//2)*(2*j+3)*spherical_jn(j+1,x)/x for j in n])
    U[0] /= 2
    correction = (U*weights)@U.T
    free = correction[1:,1:]+np.diag(4*(2*n[1:]+3)/Z**3)
    chol = np.linalg.cholesky(free)
    coeff = np.linalg.solve(chol,correction[1:,0])
    return correction[0,0]-coeff@coeff


def metric_cost(Z):
    """Independent R/(beta A)=-log(1-u^3)/6. Expand u'=1-u^3 near z=0."""
    coeff = [1.]
    for n in range(1,25):
        cubic = np.convolve(coeff,np.convolve(coeff,coeff))
        coeff.append(-cubic[n-1]/(3*n+1))
    u = Z*np.polynomial.polynomial.polyval(Z**3,coeff)
    return -np.log1p(-u**3)/6


def main():
    AE,static = dirac_data()
    coarse = sample(96,16)
    fine = sample(192,24)
    rows = []
    print('A epsilon, A beta D (Dirac):',AE,static)
    for name,index,energy,offset,target in (
            ('Einstein',1,2.,0.,3/8),('Dirac_dynamic',2,AE,0.,-1/8),
            ('Dirac_full',2,AE,static,1/4)):
        raw = (sum(fine[index])+offset)/energy
        print(name,'cutoff moment / epsilon =',raw)
        assert abs(raw-target) < 4e-8
        for j in range(8):
            Z = .5/2**j
            J = optimise(fine[0],fine[index],Z,8)+offset
            J0 = optimise(coarse[0],coarse[index],Z,5)+offset
            scaled_cost = 1/(2*(3/Z**3+J))
            relative = ''
            if index==1:
                relative = abs(scaled_cost/metric_cost(Z)-1)
                assert relative < 1e-11
            rows.append(dict(model=name,Z=Z,R_over_betaA=scaled_cost,
                             moment_over_epsilon=J/energy,limit=target,
                             abs_difference=abs(J/energy-target),
                             repeat_difference=abs(J-J0)/energy,
                             unwindowed_cutoff_moment=raw,metric_rel_error=relative))
        print('  narrowest window:',rows[-1]['moment_over_epsilon'])
        assert rows[-1]['abs_difference'] < 1e-5
    with Path(__file__).with_suffix('.csv').open('w',newline='') as file:
        writer = csv.DictWriter(file,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:f'{v:.14g}' if isinstance(v,(float,np.floating)) else v
                             for k,v in row.items()})


if __name__ == '__main__':
    main()
