"""Analytic benchmark only. SI units. No holdouts or measured data."""
from math import pi, sin, sqrt, isclose
import mpmath as mp

c, G, alpha = 299792458, 6.67430e-11, 1.e-6
R, M, cs, v = .1, 10., 5000., .01
s, mu = cs/c, G*M/c**2
C = mu/R
E = .75*M*v*v
for n in [1,2]:
    w = pi*n*cs/R
    k = w/c
    q = v/w
    gain = 2*s*s/(1-s*s)*sin(k*R)/(k*R)
    Q = -3*alpha*mu*q*gain/R
    P = c**5/(2*G*alpha)*(k*Q)**2
    print(f'n={n} f_Hz={w/(2*pi):.8g} q_m={q:.8g} Q_m={Q:.8g} P_W={P:.8g} P/E_per_s={P/E:.8g}')
    # Independent, high precision direct transform of the bulk plus moving edge
    mp.mp.dps = 50
    b = mp.pi*n*mp.mpf(cs)/c
    integral = mp.quad(lambda x: (-1)**(n+1)*n*mp.pi*x*mp.sin(n*mp.pi*x)*mp.sinc(b*x), [0,1])
    check = mp.sinc(b)-(1-3*(mp.mpf(cs)/c)**2)*integral
    assert isclose(float(check), gain, rel_tol=2e-15)
    if n != 1:
        continue
    print(f'mu_m={mu:.8g} C={C:.8g} E_J={E:.8g} max_div={n*pi*v/cs:.8g}')
    print('r_m | AC amplitude | mean AC fraction per log r | static magnitude')
    for r in [.2,.4,.8,10/k]:
        frac = c**4/(2*G*alpha)*Q**2*(k*k*r+.5/r)/E
        print(f'{r:.8g} {abs(Q/r):.8g} {frac:.8g} {alpha*mu/r:.8g}')
    # Initial velocity pluck, finite front. Integrate first derivative of retarded profile.
    z = mp.mpf(cs)/c
    def front(x):
        return mp.quad(lambda y: (3*z*z-(1-3*z*z)*mp.cos(mp.pi*y))*mp.cos(b*(x+y))/2, [-x,1])
    val = mp.quad(lambda x: front(x)**2, [-1,0,1])
    loss = 12*alpha*C*float(val)
    print(f'front/E={loss:.8g} leading={3*alpha*C/pi**2:.8g}')
    assert isclose(loss,3*alpha*C/pi**2,rel_tol=1.e-7)
    # Different massive model at threshold scale, not an exact resonance calculation
    L=C*(k*R)**2
    U=sqrt(13.5/pi)*L**1.5
    print(f'Cm^2={L:.8g} U={U:.8g} R/(Cm^2)_m={R/L:.8g}')
