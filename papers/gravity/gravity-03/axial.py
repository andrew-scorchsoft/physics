"""Two-momentum metric recovery in the axial AdS4 black-brane channel.

Run with Python 3, NumPy and SciPy. Regenerates axial.csv. The unit of
length is the horizon value of the inverse warp factor u=L/a. The optical coordinate z satisfies u'=f=1-u**3. M is the cost for unit
master derivative, with the common factor 1/A removed. Measurements are
synthetic. The inverse receives only the k labels, grid and sampled M.
"""
import csv
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.polynomial import polyval, polyder
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

MOMENTA = np.array([2., 3.])
RESOLUTIONS = (8,16,32,64,128,256,512)
DEPTH = 6.


def background(z):
    """Use log(1-u) to keep the evaluation well conditioned at large z."""
    def rhs(t,w):
        s = np.exp(w)
        return -3+3*s-s*s
    sol = solve_ivp(rhs,(0,z[-1]),[0.],method='DOP853',dense_output=True,
                    max_step=.02,rtol=1e-13,atol=1e-15)
    assert sol.success
    def values(x):
        w = sol.sol(np.ravel(x))[0].reshape(np.shape(x))
        s = np.exp(w)
        return -np.expm1(w), s*(3-3*s+s*s)
    return values


def horizon_series(k):
    """Horizon-regular solution of (f F_u)_u=(k²-3u) F, F(1)=1.

    The Taylor variable is s=1-u. The other roots of f lie at |s|=sqrt(3).
    Substitution fixes the coefficients, starting with F_s(0)=(k²-3)/3.
    """
    coeff = np.ones(112)
    prev = 0.
    for n in range(len(coeff)-1):
        coeff[n+1] = ((k*k-3+3*n*(n+1))*coeff[n]+(4-n*n)*prev)/(3*(n+1)**2)
        prev = coeff[n]
    s = np.linspace(0.,1.,257)
    val = polyval(s,coeff)
    assert np.all(val > 0.) and np.sum(abs(coeff[-8:])) < 1.e-20
    residual = (s*(3-3*s+s*s)*polyval(s,polyder(coeff,2))
                +3*(1-s)**2*polyval(s,polyder(coeff))-(k*k-3+3*s)*val)
    np.testing.assert_allclose(residual,0.,atol=2e-13)
    return coeff/val[-1]


def forward(z,metric,k):
    """M(0)=0 and M'=1/(2 r²) for r the bounded solution with r(0)=1."""
    coeff = horizon_series(k)
    x,w = leggauss(8)
    h = np.diff(z)
    grid = z[:-1,None]+h[:,None]*(x+1)/2
    u,_ = metric(grid)
    r = polyval(1-u,coeff)
    M = np.r_[0., np.cumsum(h*((1/r**2)@w)/4)]
    # Independent regular solution y, y(0)=0, y'(0)=1. Check M=y/(2r).
    def ode(t,state):
        u,f = metric(t)
        return state[1],f*(k*k-3*u)*state[0]
    sol = solve_ivp(ode,(0,z[-1]),[0.,1.],t_eval=z,method='DOP853',
                    max_step=.025,rtol=1e-13,atol=1e-15)
    assert sol.success and np.all(np.diff(M)>0)
    r = polyval(1-metric(z)[0],coeff)
    np.testing.assert_allclose(M,sol.y[0]/(2*r),rtol=2e-12,atol=1e-14)
    return M


def dynamic_check(z,metric,k):
    """Independent sign and energy check at nonzero frequency, exp(ikx-iwt).

    Integrate A_t, A_x from F_zt, F_zx in radial gauge. Check their curl
    against the dual expression for F_tx, and the two energy densities.
    T_ty=1, T_xy=-w/k, A=16 pi G/L². A_t,A_x here are KK potentials.
    """
    w,L,G = 2.1,1.3,.017
    A = 16*np.pi*G/L**2
    def ode(t,state):
        phi,dphi,At,Ax = state
        b,f = metric(t)
        return dphi,(f*(k*k-3*b)-w*w)*phi,1j*k*b*f*phi,-1j*w*b*phi
    sol = solve_ivp(ode,(0,z[-1]),[0j,-1j*A/k,0j,0j],t_eval=z,
                    method='DOP853',max_step=.02,rtol=1e-13,atol=1e-16)
    assert sol.success
    phi,dphi,At,Ax = sol.y[:,1:]
    b,f = metric(z[1:])
    Ftx = -1j*w*Ax-1j*k*At
    Fzt,Fzx = 1j*k*b*f*phi,-1j*w*b*phi
    curl = max(abs(Ftx-(b*dphi-f*phi)))
    maxwell = (L/b)**2/(32*np.pi*G)*(abs(Fzt)**2/f+abs(Fzx)**2+abs(Ftx)**2)
    energy = (abs(dphi-f*phi/b)**2+(k*k*f+w*w)*abs(phi)**2)/(2*A)
    mismatch = max(abs(energy-maxwell))
    assert curl < 3e-12 and mismatch < 3e-12
    # The leading z^3 coefficients of At and Ax obey stress conservation.
    np.testing.assert_allclose(3*sol.y[2:,1]/(A*z[1]**3),[1.,-w/k],atol=2e-5)
    return curl,mismatch


def cross_ratio(M):
    a,b,c,d = M[:-3],M[1:-2],M[2:-1],M[3:]
    return ((c-a)/(b-a))*((d-b)/(d-c))


def inverse(z,M,k):
    """Four-sample comparison on each cell, then b''=Q b from the UV end."""
    h = z[1]-z[0]
    np.testing.assert_allclose(np.diff(z),h,atol=1e-14)
    centres = (z[:-3]+z[3:])/2
    C = cross_ratio(M)
    if np.any(C <= 4):
        raise ArithmeticError('nonpositive or unresolved comparison potential')
    # asinh(sqrt(C-4)/2) = acosh(sqrt(C)/2), stable near 4.
    V = np.arcsinh(np.sqrt(C-4)/2)**2/h**2
    f = (V[:,1]-V[:,0])/(k[1]**2-k[0]**2)
    Q = V[:,0]-k[0]**2*f
    # Extend the first cubic over the 1.5h gap to the boundary.
    interp = CubicSpline(centres,Q,extrapolate=True)
    sol = solve_ivp(lambda t,Y:(Y[1],interp(t)*Y[0]),(0.,centres[-1]),[0.,1.],
                    t_eval=centres,method='DOP853',max_step=h,rtol=3e-13,atol=1e-15)
    assert sol.success
    return centres,V,f,Q,sol.y[0],C


def tail_temperature(z,M):
    """Fixed 1/8 spacing to limit cancellation of C-4 far down the throat.

    Compare each four-point window with its copy one optical unit deeper.
    C-4 decays as const exp(-4 pi T z). Use the second (higher k) channel.
    """
    stride = round(.125/z[1])
    Z = z[::stride]
    excess = cross_ratio(M[::stride,1])-4
    np.testing.assert_allclose(np.diff(Z),.125)
    assert np.all(excess>0)
    return [np.log(excess[j]/excess[j+8])/(4*np.pi) for j in (16,24,32)]


def main():
    n = RESOLUTIONS[-1]
    z = np.linspace(0.,DEPTH,int(DEPTH*n)+1)
    metric = background(z)
    M = np.column_stack([forward(z,metric,k) for k in MOMENTA])
    curl,energy = np.max([dynamic_check(z,metric,k) for k in MOMENTA],axis=0)
    print('Dual curl and energy errors:',curl,energy)
    rows = []
    for res in RESOLUTIONS:
        sub = slice(None,None,n//res)
        Z,values = z[sub],M[sub]
        temps = tail_temperature(Z,values)
        row = dict(cells_per_unit=res,h=1/res,T_2_to_3=temps[0],T_3_to_4=temps[1],
                   T_4_to_5=temps[2],T_true=3/(4*np.pi))
        try:
            t,V,f,Q,b,C = inverse(Z,values,MOMENTA)
        except ArithmeticError:
            row.update(unresolved=int(np.count_nonzero(cross_ratio(values)<=4)))
            rows.append(row)
            print(row)
            continue
        # Only the scoring routine receives the true metric at these centres.
        u,f0 = metric(t)
        V0 = f0[:,None]*(MOMENTA**2-3*u[:,None])
        assert np.all(f>0.) and np.all(b>0.)
        mask = t<=3.
        row.update(unresolved=0,V_abs=max(abs(V-V0).ravel()),
                   f_abs=max(abs(f-f0)),Q_abs=max(abs(Q+3*u*f0)),b_abs=max(abs(b-u)),
                   f_rel_to_z3=max(abs(f[mask]/f0[mask]-1)),
                   a_rel_to_z3=max(abs(u[mask]/b[mask]-1)),z_max=t[-1])
        rows.append(row)
        print(f"h=1/{res}, f_abs={row['f_abs']:.4g}, b_abs={row['b_abs']:.4g}")
    # Smooth clean synthetic samples should give second-order convergence.
    assert not any(r['unresolved'] for r in rows)
    for column in ('V_abs','f_abs','Q_abs','b_abs'):
        errors = np.array([r[column] for r in rows[-4:]])
        np.testing.assert_allclose(errors[:-1]/errors[1:],4.,rtol=.02)
    assert row['f_abs'] < 1.1e-6 and row['b_abs'] < 1.2e-6
    print('Three temperature estimates:',*temps,'exact:',row['T_true'])
    assert abs(temps[-1]/row['T_true']-1) < .001
    with Path(__file__).with_suffix('.csv').open('w',newline='') as out:
        writer = csv.DictWriter(out,fieldnames=rows[0].keys(),lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({key:f'{val:.13g}' for key,val in row.items()})


if __name__ == '__main__':
    main()
