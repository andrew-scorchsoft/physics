"""Post-recombination linear two-fluid propagator with a coherent, variable-mass phase."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import jv, jvp
from model import O_B, O_C, O_P, C_OVER_H, totals, trajectory, values

HERE = Path(__file__).resolve().parent
HC = 1.973269804e-7 / 3.085677581491367e22  # eV Mpc
C = 299792.458  # km/s
BACK = trajectory(-np.log(3501.), .03)
MREF = 1e-20


def history(z):
    n = -np.log1p(z)
    return values(n, BACK(n))


def jeans(z, m0, coupled=True):
    """Phase self-gravity balance in the unscreened, short-wavelength limit."""
    v = history(z)
    om = O_C * v['fr'] if coupled else O_C
    m = m0 * (v['mass'] if coupled else 1.) / HC
    return (6*om*(1+v['alpha'] if coupled else 1.)*m*m/(C_OVER_H**2*(1+z)))**.25


def propagate(zi, zf, k, m0, coupled=True, seed='growing', hot=False, rtol=3e-9):
    ni, nf = -np.log1p([zi, zf])
    k = np.atleast_1d(k)
    rate = ((O_B+O_C)*np.exp(-3*ni)/totals(ni)[0]**2)**.55
    initial = np.array([1., rate, 1., rate])
    if seed == 'baryon_lag':
        initial[:2] *= .5
    if seed == 'zero_velocity':
        initial[[1,3]] = 0.
    identity = seed == 'basis'
    if identity:
        initial = np.eye(4)
    else:
        initial = initial[:,None]
    state = np.repeat(initial[:,:,None], k.size, axis=2)
    def rhs(n, y):
        db, vb, dn, vn = y.reshape(state.shape)
        v = values(n, BACK(n)); h, hd, _ = totals(n); a = np.exp(n)
        ob = O_B/(a**3*h*h); op = O_C*(v['fr'] if coupled else 1.)/(a**3*h*h)
        grav = 1.5*(ob*db + op*dn); drag = 2+hd/h**2
        mass = m0*(v['mass'] if coupled else 1.)/HC
        wave = (k/a)**4/(4*mass**2*(h/C_OVER_H)**2)
        kraft = 0.
        if coupled:
            kraft = 1.5*op*v['alpha']*k*k/(k*k+a*a*v['mr2']/C_OVER_H**2)
        # Optional thermal sensitivity: smooth reionisation around z=8, asymptotic
        # 12 km/s post-reionisation; not a hydrodynamics or reionisation model.
        sound_sq = 144*.5*(1+np.tanh((n+np.log(9.))/.045)) if hot else 0.
        baryon_pressure = sound_sq*(k*C_OVER_H/(C*a*h))**2
        return np.array([vb, -drag*vb+grav-baryon_pressure*db, vn,
                         -(drag+(v['d'] if coupled else 0.))*vn+grav+(kraft-wave)*dn]).ravel()
    sol = solve_ivp(rhs, (ni, nf), state.ravel(), method='DOP853', rtol=rtol, atol=rtol*.02)
    if not sol.success:
        raise RuntimeError(sol.message)
    final = sol.y[:,-1].reshape(state.shape)
    return final if identity else final[:,0,:]


def shape(zi, zf, k, m0, coupled=True, seed='growing', hot=False, **kwargs):
    v = history(zf); wp = O_C*(v['fr'] if coupled else 1.)
    def total(y):
        return (O_B*y[0]+wp*y[2])/(O_B+wp)
    wave = propagate(zi,zf,k,m0,coupled,seed,hot,**kwargs)
    cold = propagate(zi,zf,k,np.inf,coupled,seed,hot,**kwargs)
    return (total(wave)/total(cold))**2


def hu(m0):
    x = brentq(lambda x: (np.cos(x**3)/(1+x**8))**2-.5, 0, 1)
    return 9*x/1.61*(m0/1e-22)**(4/9)


def write_csv(fname, keys, rows):
    with (HERE/fname).open('w') as f:
        w = csv.writer(f,lineterminator='\n'); w.writerow(keys); w.writerows(rows)


def validate_eds():
    # Constant mass, one component and EdS expansion. Independent Bessel solution with normalised initial displacement/velocity.
    ni, nf = -np.log(100.), -np.log(7.)
    residuals = []
    for xi in [.2,.9,2.,4.,7.,10.]:
        def basis(x):
            orders = np.array([-2.5, 2.5])
            return np.array([np.sqrt(x)*jv(orders,x),
                             -.5*np.sqrt(x)*(.5*jv(orders,x)+x*jvp(orders,x))])
        weights = np.linalg.solve(basis(xi), [1.,1.])
        x = lambda n: xi*np.exp(-.5*(n-ni))
        eq = lambda n,y: [y[1],-.5*y[1]-(x(n)**2/4-1.5)*y[0]]
        y = solve_ivp(eq, (ni,nf), [1.,1.], method='DOP853', rtol=1e-11,atol=1e-13).y[:,-1]
        residuals.extend(abs(y-basis(x(nf))@weights)/np.maximum(1,abs(y)))
    return max(residuals)


def main():
    zf = 5.9
    rows = []
    curves = []
    for zi,seed,hot in [(99,'growing',False),(49,'growing',False),(199,'growing',False),
                         (99,'baryon_lag',False),(99,'zero_velocity',False),(99,'growing',True)]:
        for m in ([1e-22,1e-21,MREF,1e-19] if zi == 99 and seed == 'growing' and not hot else [MREF]):
            scale = jeans(zi,m,False)
            k = np.linspace(.003,1.9,85)*scale
            for coupled in (True,False):
                power = shape(zi,zf,k,m,coupled,seed,hot)
                ix = np.flatnonzero(power<=.5)[0]
                # Refine the half-power crossing by directly evaluating the ODE.
                half = brentq(lambda kk:shape(zi,zf,[kk],m,coupled,seed,hot)[0]-.5,k[ix-1],k[ix],xtol=1e-6)
                phu = shape(zi,zf,[hu(m)],m,coupled,seed,hot)[0]
                rows.append([zi,zf,seed,hot,m,coupled,jeans(zi,m,coupled),jeans(zf,m,coupled),half,hu(m),phu])
                if zi == 99 and seed=='growing' and m==MREF:
                    curves.extend([zi,zf,hot,coupled,m,ki,pi] for ki,pi in zip(k,power))
    write_csv('conditional-scales.csv','zi zf initial thermal m0_eV coupled kJ_initial_Mpcinv kJ_final_Mpcinv conditional_k_half_power_Mpcinv canonical_Hu_k_half_power_Mpcinv power_at_Hu_k'.split(),rows)
    write_csv('conditional-shape.csv','zi zf thermal coupled m0_eV k_Mpcinv power_ratio_wave_to_own_cold'.split(),curves)
    k = np.array([1.,10.,hu(MREF),100.,200.,350.])
    matrix = propagate(99,zf,k,MREF,seed='basis')
    rows = [[ki, *matrix[:,:,i].ravel()] for i,ki in enumerate(k)]
    write_csv('green-matrix.csv',['k_Mpcinv']+[f'G{i}{j}' for i in range(4) for j in range(4)],rows)
    ni = -np.log(100.); f = ((O_B+O_C)*np.exp(-3*ni)/totals(ni)[0]**2)**.55
    basis_sum = np.einsum('ijk,j->ik',matrix,[1,f,1,f])
    combined = propagate(99,zf,k,MREF)
    tight = shape(99,zf,k,MREF,rtol=3e-11)
    ordinary = shape(99,zf,k,MREF)
    report = {'Hbar_c_eV_Mpc':HC,'eds_bessel_max_scaled_abs':float(validate_eds()),
              'matrix_superposition_max_scaled_abs':float(np.max(abs(basis_sum-combined)/np.maximum(1,abs(combined)))),
              'tolerance_rerun_max_abs_power':float(np.max(abs(tight-ordinary))),
              'epochs':{}}
    for z in (3400,199,99,49,zf):
        v=history(z); j=jeans(z,MREF); a=1/(1+z)
        report['epochs'][str(z)]={key:float(v[key]) for key in ['mass','d','alpha','fr','horizon_mass']}
        report['epochs'][str(z)].update(kJ_Mpcinv=float(j), mtheta_over_H=float(MREF*v['mass']/HC*C_OVER_H/v['h']),
                                       kJphysical_over_mtheta=float(j/a/(MREF*v['mass']/HC)),
                                       a_mrad_over_kJ=float(a*np.sqrt(v['mr2'])/C_OVER_H/j))
    assert report['eds_bessel_max_scaled_abs']<1e-9 and report['matrix_superposition_max_scaled_abs']<1e-7 and report['tolerance_rerun_max_abs_power']<1e-7
    (HERE/'wave-checks.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':
    main()
