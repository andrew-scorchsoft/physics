"""Full homogeneous two-field system versus the dust approximation, without time averaging the output."""
import numpy as np
from scipy.integrate import solve_ivp
from cosmology import B, R, NI, HERE, write, evolve, load_bao

def check(ell, c, freq, phase, tol):
    ti = .6
    d = (1-B-R-c)/.64
    cold = c*np.exp(-3*NI)
    # v=chi_dot/(M H*), w=f theta_dot/(M H*), q=m f sin(theta)/(M H*).
    # Positive cos(theta) picks the well about zero.
    start = [ti, 0., np.sqrt(6*cold)*np.cos(phase), np.sqrt(6*cold)*np.sin(phase), 0.]
    def h2(n,t,v,w,q):
        return B*np.exp(-3*n)+R*np.exp(-4*n)+d*(1-t*t)+(v*v+w*w+q*q)/6
    def eq(n, state):
        t,v,w,q,_ = state
        P = 1-t*t
        h = np.sqrt(h2(n,*state[:4]))
        beta = t/ell
        a = P/(2*ell*t)      # M d ln t / d chi
        b = a+beta           # M d ln f / d chi
        omega = freq*P*np.sqrt(1-(q/(2*freq*ell*t))**2)
        return [P*v/(2*ell*h), -3*v+(b*w*w-a*q*q+3*beta*d*P)/h,
                -3*w+(-b*v*w-omega*q)/h, (a*v*q+omega*w)/h, np.exp(-n)/h]
    n = np.linspace(NI,0.,5001)
    out = solve_ivp(eq,(NI,0.),start,method='DOP853',atol=tol*.01,rtol=tol,t_eval=n,dense_output=True)
    assert out.success
    t,v,w,q,dist = out.y
    h = np.sqrt(h2(n,t,v,w,q))
    approx = evolve(ell,c)(n)
    frac = (w*w+q*q)/6*np.exp(3*n)/c
    mass = (1-t*t)/.64
    assert np.max(abs(q/(2*freq*ell*t))) < .1
    # Test shape without assigning an instantaneous H to a finite redshift bin.
    z = np.unique(load_bao()[0])
    grid = -np.log1p(z)
    def shape(distance):
        return distance/distance[-1]
    full = shape(dist[-1]-out.sol(grid)[4])
    dust = shape(evolve(ell,c)(grid)['distance'])
    reference = shape(evolve(np.inf,c)(grid)['distance'])
    return dict(max_distance_shape_error=max(abs(full/dust-1)),
        dust_vs_reference_same_c=max(abs(dust/reference-1)),
        mstar=freq,phase_over_pi=phase/np.pi,tol=tol,
        min_m_over_H=min(freq*.64*mass/h),
        max_action_error=max(abs(frac/mass-1)),
        max_H_error=max(abs(h/approx['h']-1)),
        max_mass_error=max(abs(mass/approx['ratio']-1)),
        end_H_error=h[-1]/approx['h'][-1]-1)
if __name__=='__main__':
    fits=np.genfromtxt(HERE/'fits.csv',delimiter=',',names=True)
    row=fits[(fits['ti']==.6)&(fits['ell']==40)][0]
    results=[]
    for phase in (0.,np.pi/4,np.pi/2):
        rows=[check(40., row['c'], f, phase, 2e-11) for f in (100.,400.,1600.)]
        fine=check(40.,row['c'],1600.,phase,2e-12)
        for k in ('max_action_error','max_H_error','max_mass_error','max_distance_shape_error'):
            assert rows[-1][k]<rows[0][k]
            assert abs(fine[k]-rows[-1][k])<1e-7
        results.extend(rows+[fine])
    write('oscillations.csv',results)
