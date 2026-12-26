"""Finite-time stress test for the critical O(N) model at leading large N.

Run python vector.py with NumPy and SciPy. Regenerates vector.csv.
Per real component, T=1, beta=1, A=48/(pi^2 C_T). Spectral input follows
Romatschke, arXiv:1904.09995, especially Eq. (17). Static weight follows
from the occupation variance. No gravitational response is used.

'dynamic' drops the exactly static atom, 'full' keeps it. 'broadened'
replaces it by a positive Lorentzian of the same integrated Kubo weight.
This last case is only a stability test, not a finite-N calculation.
The analytic inequalities do not require a Lorentzian shape. Numerical
optimisation gives trial lower bounds up to quadrature error.
"""
import csv
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss, legval
from scipy.integrate import quad
from scipy.special import spherical_jn, zeta

PI = np.pi
M = 2*np.arcsinh(.5)
A = 512.
CT = 3/(32*PI**2)
W = 6*zeta(3)/(5*PI)
XI = 27*W/(4*PI**5*CT)
WIDTH = .05
BAND = .4
FRACTION = .9
OMEGA = 3.
C = 1.5*np.log(3)+PI/(2*np.sqrt(3))


def static_weight():
    # Spatial stress eigenvalue p_x p_y/E. Angular mean of p_x²p_y²=p⁴/8.
    # The spin-two weight has no linear mixing with a uniform scalar saddle.
    def integrand(e):
        return (e*e-M*M)**2/e*np.exp(-e)/(-np.expm1(-e))**2
    D = quad(integrand,M,np.inf,epsabs=1.e-13,epsrel=1.e-13)[0]/(16*PI)
    # On e>=L drop the m^4/e term and use n(1+n) >= exp(-e)+2exp(-2e).
    L = np.sqrt(2)*M
    low = sum(np.exp(-j*L)*(2*L*L/j+6*L/j**2+6/j**3)
              for j in (1.,2.))/(16*PI)
    # Upper bound from dropping m in the variance integral.
    high = 5*W/16
    assert low < D < high
    return D,low,high


def G(r):
    # Substitute v=(1-exp(-r))^(1/3). This form remains finite at large r.
    v = np.cbrt(-np.expm1(-r))
    return r+1.5*np.log1p(v+v*v)+np.sqrt(3)*(np.arctan((2*v+1)/np.sqrt(3))-PI/6)


def certificates(x,Dlow,Dhigh):
    """Bounds on G(r(x))/x for the full weight or its specified broadening."""
    Z = x/(4*PI)
    r0 = XI*x**3/27
    # Interband B<=B0. For E<sqrt(2)m use (1-m²/E²)²<=1/4<tanh(m/2);
    # above that threshold, 1-(1-m²/E²)² >= 3m²/(2E²) > 2/(exp(E)+1).
    assert .25 < np.tanh(M/2) and 1.5*M*M > 8/np.e**2
    # A nonnegative parabolic test has |Fourier transform|<=1. G>=3r^(1/3).
    low = np.cbrt(XI/(1+Dhigh*r0/W))
    # For even h, integral one, X=||h'||, ||h||_1 <= sqrt(2 Z³/3) X.
    # The pair spectrum above OMEGA contributes >= c X² by Plancherel.
    # For |omega|<=BAND one has |hhat-1| <= a X by 1-cos(t)<=t²/2.
    c = 2/A*(1-(2*M/OMEGA)**2)**2*(1-2*(OMEGA*Z)**3/(9*PI))
    if c <= 0:
        return low,None
    a2 = BAND**4*Z**7/6
    # Minimise c X²+fraction D (1-a X)_+², then use G(r)<=r+C.
    high = (W/(FRACTION*Dlow)+W*a2/c+C)/x
    return low,high


def spectra(panels,order):
    """Return Gauss nodes and the integrable remainder after two UV terms.

    pi A B_pair/omega approaches omega²-8m²+16m⁴/omega².
    The first two contributions are integrated analytically by Parseval.
    """
    x,w = leggauss(order)
    bins = np.r_[np.linspace(0.,2*M,17),2*M+2*np.arange(1,panels+1)]
    step = np.diff(bins)[:,None]
    omega = (bins[:-1,None]+step*(x+1)/2).ravel()
    weight = (step*w/PI).ravel()
    extra = 8*M*M-omega**2
    active = omega>2*M
    y = omega[active]
    occ = np.exp(-y/2)/(-np.expm1(-y/2))
    extra[active] = 16*M**4/y**2+2*occ*(y-4*M*M/y)**2
    return omega,weight*extra,weight*WIDTH/(WIDTH**2+omega**2)


def minimum(x,D,table,terms):
    """Legendre tests on [-1,1], g0=3(1-s²)/4, other integrals zero."""
    omega,pair,peak = table
    Z = x/(4*PI)
    n = 2*np.arange(terms)
    y = omega*Z
    U = np.array([2*(-1)**(j//2)*(2*j+3)*spherical_jn(j+1,y)/y for j in n])
    U[0] /= 2
    s,w = leggauss(2*terms+3)
    basis = np.array([legval(s,np.eye(2*terms+1)[j]-np.eye(2*terms+1)[j+2])
                      for j in n])
    basis[0] /= 2
    mass = (basis*w)@basis.T
    kinetic = 4.*(2*n+3)
    kinetic[0] = 3.
    matrix = np.diag(kinetic/Z**3)-16*M*M*mass/Z+(U*pair)@U.T
    broadened = matrix+A*D*((U*peak)@U.T)

    def schur(mat):
        L = np.linalg.cholesky(mat[1:,1:])
        q = np.linalg.solve(L,mat[1:,0])
        return mat[0,0]-q@q

    dyn = schur(matrix)
    values = np.array([dyn,dyn+A*D,schur(broadened)])
    assert np.all(values>0)
    # R=1/(2K), S*=1/(2w), r=R/S*. The matrix represents A K.
    return G(A*W/values)/x


def main():
    D,lo,hi = static_weight()
    assert np.isclose(A,48/(PI*PI*CT)) and XI>1.
    assert 2/PI*np.arctan(BAND/WIDTH) >= FRACTION and OMEGA > 2*M
    print(f'm={M:.12g}, w={W:.12g}, xi={XI:.12g}, D={D:.12g}, D lower={lo:.12g}')
    coarse,fine = spectra(500,12),spectra(1000,18)
    rows = []
    for x in (1.,2.,3.,4.,5.,6.,7.,8.,10.,12.):
        low,high = certificates(x,lo,hi)
        values = minimum(x,D,fine,9)
        err = max(abs(values-minimum(x,D,coarse,6)))
        assert np.all(values>low)
        if high is not None:
            assert np.all(values[1:]<high)
        rows.append(dict(x=x,Z=x/(4*PI),G_dynamic_over_x=values[0],
                         G_full_over_x=values[1],G_broadened_over_x=values[2],
                         max_repeat_difference=err,full_or_broadened_lower=low,
                         full_or_broadened_upper='' if high is None else high))
        print(f'x={x:g}  G/x={values}  difference={err:.3g}')
    assert rows[0]['full_or_broadened_lower'] > 1.017
    assert rows[7]['full_or_broadened_upper'] < .991
    with Path(__file__).with_suffix('.csv').open('w',newline='') as out:
        writer = csv.DictWriter(out,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:f'{v:.14g}' if isinstance(v,(np.floating,float)) else v
                             for k,v in row.items()})


if __name__ == '__main__':
    main()
