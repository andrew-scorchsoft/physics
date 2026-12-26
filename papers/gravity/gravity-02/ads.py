"""Boosted boundary disks to local AdS4 tidal tensors, at first order.

Run with Python 3, NumPy and SciPy. Output: ads.csv next to this script.
All scales are synthetic. Poincare coordinates (t,x,y,z), signature -+++.
P is a homogeneous traceless boundary stress, with P_tt = P_ti = 0.
We use real Fourier packets per unit boundary area, not finite total energies.
The forward solver integrates the perturbed HRT area on tilted hemispheres.
The inverse uses only their entropy variations, the disk settings and the
AdS dictionary. The reference solution differentiates the full metric,
independently of the inverse. Neither calculation uses cosmological data.
"""
import csv
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import jv, jn_zeros, spherical_jn

L, G, V = 1.3, .017, .6
TIME, Z = .27, .67
OMEGA = np.array([.85, 2.30, 4.15])
# Rows correspond to omega. Columns are plus and cross amplitudes.
AMPLITUDE = np.array([[.8+.1j, -.4+.2j], [-.35+.3j, .6-.1j], [.15-.45j, -.1+.3j]])
KAPPA = 16*np.pi*G/(3*L**2)
ETA = np.diag([-1., 1., 1., 1.])
ANGLES = np.array([0., np.pi/4])
J = np.array([[0., 1.], [-1., 0.]])  # epsilon_{ikz}
NOISE = 1.e-9  # hypothetical independent absolute rms error per raw entropy
EPS = np.zeros((3,3,3))
EPS[0,1,2] = EPS[1,2,0] = EPS[2,0,1] = 1.
EPS -= EPS.transpose(1,0,2).copy()


def close(a,b,tol=3.e-12):
    np.testing.assert_allclose(a,b,atol=tol,rtol=tol)


def matrix(pair):
    p,c = pair
    return np.array([[p,c],[c,-p]])


def signal(time):
    return matrix(np.real(np.exp(-1j*time*OMEGA) @ AMPLITUDE))


def metric_jets(time,z,parameter):
    """Exact t,z derivatives through order two of g = (L/z)^2 (eta + s h)."""
    q = OMEGA
    x = q*z
    F = 3*(np.sin(x)-x*np.cos(x))/q**3
    Fz = 3*z*np.sin(x)/q
    Fzz = 3*(np.sin(x)/q+z*np.cos(x))
    close(Fzz-2*Fz/z+q*q*F,0.)
    def h(radial,t_derivatives):
        modes = radial*(-1j*q)**t_derivatives*np.exp(-1j*time*q)
        out = np.zeros((4,4))
        out[1:3,1:3] = KAPPA*matrix(np.real(modes @ AMPLITUDE))
        return parameter*out
    base = ETA+h(F,0)
    factor = (L/z)**2
    dg = np.zeros((4,4,4),complex)
    ddg = np.zeros((4,4,4,4),complex)
    dg[0] = factor*h(F,1)
    dg[3] = factor*(h(Fz,0)-2*base/z)
    ddg[0,0] = factor*h(F,2)
    ddg[0,3] = ddg[3,0] = factor*(h(Fz,1)-2*h(F,1)/z)
    ddg[3,3] = factor*(h(Fzz,0)-4*h(Fz,0)/z+6*base/z**2)
    return factor*base,dg,ddg


def curvature(g,dg,ddg):
    """Full nonlinear Christoffel symbols and Ricci/Weyl tensors, no TT shortcut."""
    inv = np.linalg.inv(g)
    # C_abc = g_ad Gamma^d_bc. Leading derivative index in dg and ddg.
    def first(d):
        return (d.transpose(1,0,2)+d.transpose(1,2,0)-d)/2
    conn = np.einsum('ai,ibc->abc',inv,first(dg))
    derivative = np.empty_like(ddg)
    for j in range(4):
        derivative[j] = (np.einsum('ai,ibc->abc',inv,first(ddg[j]))
                         -np.einsum('ai,ibc->abc',inv@dg[j],conn))
    # R^a_bcd = partial_c Gamma^a_db + Gamma^a_ce Gamma^e_db - (c<->d).
    mixed = derivative.transpose(1,3,0,2)+np.einsum('ace,edb->abcd',conn,conn)
    riemann = np.einsum('ai,ibcd->abcd',g,mixed-mixed.swapaxes(2,3))
    ric = np.einsum('ac,abcd->bd',inv,riemann)
    schouten = .5*(ric-g*np.trace(inv@ric)/6)
    part = np.einsum('ac,bd->abcd',g,schouten)
    weyl = riemann-part+part.swapaxes(0,1)+part.swapaxes(2,3)-part.transpose(1,0,3,2)
    return ric,weyl


def reference(time,z):
    """Complex step in perturbation amplitude, not in spacetime position."""
    step = 1.e-22
    jets = metric_jets(time,z,1j*step)
    ric,weyl = curvature(*jets)
    close(weyl.real,0.,3.e-10)
    close((ric+3*jets[0]/L**2).imag/step,0.,3.e-10)
    # Background Weyl vanishes, so the tetrad variation contributes zero.
    w = (z/L)**4*weyl.imag/step
    close(np.einsum('ac,abcd->bd',ETA,w),0.)
    E = w[1:,0,1:,0]
    B = np.einsum('ikl,klj->ij',EPS,w[1:,1:,1:,0])/2
    for a in (E,B):
        close(a,a.T)
        close(np.trace(a),0.)
        close(a[2],0.)
    return np.array([E[:2,:2], B[:2,:2]])


def transfer(x):
    return 1. if x==0 else 8*jv(2,x)/x**2


def norm(radius,v):
    return .5*np.pi**2*radius**3*v**2/(1-v*v)


# Gauss radial quadrature on [0,1], periodic angular quadrature.
U,WEIGHT = leggauss(36)
U,WEIGHT = (U[:,None]+1)/2, WEIGHT[:,None]/2
PHI = (2*np.pi/96)*np.arange(96)[None,:]
CP,SP = np.cos(PHI), np.sin(PHI)
D_PHI = 2*np.pi/PHI.size


def forward(freq,radius,v,angle,stress):
    """Complex disk entropy for a single Fourier mode, centre t=0.

    CFT integral: U = rho/R. HRT integral: U = cos(theta) = z/R on the
    unperturbed hemisphere. The tilted proper radial tangent has boundary
    time component gamma v cos(phi). The first shape variation vanishes
    by extremality with fixed anchor. Use spherical_jn for small qz.
    """
    gamma = 1/np.sqrt(1-v*v)
    n = np.array([np.cos(angle),np.sin(angle)])
    perp = np.array([-n[1],n[0]])
    P = matrix(stress)
    k = freq*gamma*v
    Tuu = (gamma*v)**2*(n @ P @ n)
    modular = np.pi*radius**3*Tuu*D_PHI*np.sum(
        WEIGHT*U*(1-U**2)*np.exp(-1j*k*radius*U*CP))
    expected = norm(radius,v)*(n @ P @ n)*transfer(k*radius)
    a = gamma*CP[...,None]*n + SP[...,None]*perp
    b = -gamma*SP[...,None]*n + CP[...,None]*perp
    def projected(vec):
        return np.einsum('...i,ij,...j->...',vec,P,vec)
    area_trace = U**2*projected(a)+projected(b)
    x = freq*radius*U
    F = 3*x*x*spherical_jn(1,x)/freq**3
    phase = np.exp(-1j*k*radius*np.sqrt(1-U**2)*CP)
    hrt = L**2/(8*G)*D_PHI*np.sum(WEIGHT*KAPPA*F*phase*area_trace/U**2)
    scale = .5*np.pi**2*radius**3
    close(hrt/scale,expected/scale)
    close(modular/scale,expected/scale)
    return np.array([hrt,modular,expected])


def boundary(radius):
    """Independent entropy oracle using the tilted HRT integrals."""
    raw = np.array([[forward(q,radius,V,angle,s) for q,s in zip(OMEGA,AMPLITUDE)]
                    for angle in ANGLES])
    estimates = [matrix(np.real(raw[:,:,0] @ np.exp(-1j*OMEGA*time))/norm(radius,V))
                 for time in (TIME-Z,TIME+Z)]
    deviation = np.max(abs(raw[:,:,:2]-raw[:,:,2,None]))/norm(radius,V)
    return np.array(estimates),deviation


def invert(P,z):
    """Reconstruct orthonormal components in the homogeneous TT sector."""
    K = 8*np.pi*G*z**3/L**4
    minus,plus = P
    return .5*K*np.array([-(minus+plus),J@(minus-plus)])


def main():
    # Check the local identity across independent depths and times.
    for t in [-.47,.27,1.04]:
        for z in [.17,.67,1.31]:
            close(invert([signal(t-z),signal(t+z)],z),reference(t,z))
    ref = reference(TIME,Z)
    K = 8*np.pi*G*Z**3/L**4
    print('Reference [E, B] transverse blocks:',ref,sep='\n')
    print('Max absolute discrepancies are in orthonormal curvature units.')
    # Null checks use direct HRT integrals, including both polarizations.
    root = jn_zeros(2,1)[0]
    r0 = root*np.sqrt(1-V*V)/(OMEGA[-1]*V)
    tests = []
    for angle in ANGLES:
        tests.append(abs(forward(OMEGA[-1],1.,0.,angle,AMPLITUDE[-1])[0]))
        tests.append(abs(forward(OMEGA[-1],r0,V,angle,AMPLITUDE[-1])[0])/norm(r0,V))
    tests.append(abs(forward(OMEGA[0],.5,V,0.,[0.,1.])[0])/norm(.5,V))
    close(tests,0.)
    print('First J2 zero and blind radius:',root,r0,'max null amplitude',max(tests))

    rows = []
    for radius in (.8,.4,.2,.1,.05,.025,.0125,.00625):
        first,err = boundary(radius)
        half,_ = boundary(radius/2)
        result = invert(first,Z)
        extrap = invert((4*half-first)/3,Z)
        bias = np.max(abs(result-ref))
        rich = np.max(abs(extrap-ref))
        # Weighted position variance R^2/6 implies the following curvature bound.
        d2 = np.max((OMEGA**2)@abs(AMPLITUDE))
        bound = K*(V*radius)**2*d2/(12*(1-V*V))
        if bias>bound+1.e-13:
            raise ArithmeticError('finite-radius bias exceeds smoothness bound')
        # Independent, mean-zero errors on the four scalar entropy inputs.
        # Richardson uses eight, with independent errors at the two radii.
        rms = K*NOISE/(np.sqrt(2)*norm(radius,V))
        rich_rms = rms*np.sqrt(1025)/3
        rows.append([radius,err,bias,bound,rich,rms,rich_rms,*result[:,0,:].ravel()])
        print(f'R={radius:7g}  disk discrepancy={err:.3g}  bias={bias:.6g}  '
              f'extrapolated={rich:.6g}  rms={rms:.6g}')
    close([rows[3][2]/rows[4][2],rows[3][4]/rows[4][4]],[4.,16.],.007)
    headings = ['R','max_disk_error_over_normalisation','max_tidal_bias',
                'smoothness_bound','max_extrapolated_bias','rms_per_component_sigma1e-9',
                'extrapolated_rms_per_component_sigma1e-9','E_xx','E_xy','B_xx','B_xy']
    with Path(__file__).with_suffix('.csv').open('w',encoding='utf-8',newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow(headings)
        writer.writerows([[f'{value:.12g}' for value in row] for row in rows])
    print('All AdS disk, metric and inversion checks passed.')


if __name__ == '__main__':
    main()
