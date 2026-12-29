"""D257 sensitivity estimates, SI. This does not read measurements or holdouts."""
from math import hypot, log, pi, sin, sqrt

c, Gstar, M, R, cs, v, alpha = 299792458, 6.67430e-11, 10., .1, 5000., .01, 1.e-6
a, b, d = .2, .4, .8
mu = Gstar*M/c**2
f, s = cs/(2*R), cs/c
Q = -alpha*mu*6*s*s/(1-s*s)*sin(pi*s)/(pi*s)*v/(pi*cs)
for x, y in [(a, b), (b, d)]:
    y0 = mu*(1/x-1/y)
    line = Q*(1/y-1/x)
    dc = Q**2*(1/y**2-1/x**2)/4
    print(f'{x}–{y} m: tensor {y0:.7g}, static extra {alpha*y0:.7g}, '
          f'fundamental {line:.7g}, direct exponential mean {dc:.7g}')
    print('precision/signal', *(f'{7.6e-21/abs(z):.5g}' for z in (y0, line, dc)))

line = Q*(1/b-1/a)
for power in (1, 2):
    denom = a**(-power)-b**(-power)
    print('fractional uncertainty', power, hypot(
        power*.001, power*.01, power*.001,
        *(power*.0001/r**(power+1)/denom for r in (a, b))))
nu = 4.29e14
print('phase (rad), ideal synchronous counting uncertainty',
      nu*line/f, sqrt(2)/(4*nu*sqrt(1e6*1e6)))
print('1 nm centre shift, fractional quadrupole coefficient, missed pluck mass',
      mu*(a**-2-b**-2)*1e-9, mu*R**2*(a**-3-b**-3),
      mu*(1/a-1/b)*.75*v**2/c**2)
beta = 2*pi*f*1e-12/c
print('pm vibration Doppler amplitude, time dilation, matching displacement (m)',
      beta, -beta**2/4, line*1e-12/beta)
print('height (m) in 9.81 m/s^2', line*c**2/9.81)

dgamma = -2*alpha/(1+alpha)
print('gamma-1, BD, Voisin coupling cap, SEP contrast',
      dgamma, .5/alpha-1.5, 1/(2*140000+3), .149*dgamma)
dt = 2*1.3271244e20/c**3*log(4)*dgamma
print('solar extra delay (ps), target (ps), one-way range precision (mm)',
      dt*1e12, abs(dt)*1e12/5, abs(dt)*c*1e3/10)
