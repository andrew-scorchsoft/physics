"""D259 track B. Static exchange from a positive Kallen-Lehmann measure: 4 pi r V = F(r) = int drho(mu^2) exp(-mu r).
Shows local exponent n = -d ln V/d ln r, and what a few radii can and cannot tell."""
import numpy as np
from scipy.integrate import quad
def F(name, r):
    if name == 'massless particle': return 1.0
    if name == 'massive particle, m=1': return np.exp(-r)
    if name == 'two massless scalars (phi^2)':      # density 1/(8 pi) in mu^2, cancel pi's
        return quad(lambda x: 2*x*np.exp(-x)/(16*np.pi**2), 0, np.inf)[0]/r**2       # x=mu r
    if name == 'two scalars of mass 1/2, gap 1':    # density ~ sqrt(1-1/mu^2)
        return quad(lambda t: 2*(1+t)*np.exp(-t*r)*np.sqrt(1-1/(1+t)**2), 0, np.inf)[0]*np.exp(-r)/(16*np.pi**2)
    if name == 'four massless quanta (Delta=4)':
        return quad(lambda x: 2*x**5*np.exp(-x), 0, np.inf)[0]/r**6
    if name == 'gapless continuum below 0.001':     # no atom at zero, imitates 1/r for r<<1000
        z = 1e-3*r; return -2*(np.exp(-z)*(z+1)-1)/z**2 if z > .1 else quad(lambda x: 2*x*np.exp(-x*z), 0, 1, epsabs=0, epsrel=1e-13)[0]
names = ['massless particle','massive particle, m=1','two massless scalars (phi^2)','two scalars of mass 1/2, gap 1',
         'four massless quanta (Delta=4)','gapless continuum below 0.001']
print('local exponent n of V ~ r^-n at r =', *['%8g'%r for r in (1,10,30,1e3,1e5)])
for s in names:
    o = []
    for r in (1,10,30,1e3,1e5):
        if ('mass 1' in s or 'm=1' in s) and r > 100: o.append('  exp   '); continue
        a, b = F(s, r*.99), F(s, r*1.01); o.append('%8.4f'%(1-(np.log(b)-np.log(a))/np.log(1.01/.99)))
    print('%-34s'%s, *o)
print('\ndirect Euclidean check of the phi^2 row: int dtau [1/(4 pi^2 x^2)]^2 against F/(4 pi r), both for <phi^2 phi^2>_c = 2G^2, r=2')
r = 2.0
lhs = quad(lambda t: 2/(4*np.pi**2*(t*t+r*r))**2, -np.inf, np.inf)[0]   # <phi^2 phi^2>_c = 2 G^2
rhs = 2*quad(lambda m: 2*m*np.exp(-m*r)/(16*np.pi**2), 0, np.inf)[0]/(4*np.pi*r)
print(lhs, rhs)
# numbers for the outside clock
G,c,h,hb,kB,e0 = 6.67430e-11,299792458.,6.62607015e-34,1.054571817e-34,1.380649e-23,8.8541878128e-12
da, nu, d = 4.07873e-39, 429.228e12, 0.1
print('\nredshift difference a=0.2,b=0.4 m: %.3e'%(G*10/c**2*2.5))
print('Casimir-Polder Sr clock, ideal wall at 0.1 m, T=0: %.2e;  300 K: %.2e'%(-3*hb*c*da/(32*np.pi**2*e0*d**4)/(h*nu), -kB*300*da/(16*np.pi*e0*d**3)/(h*nu)))
print('energy moved / rest energy: %.3e'%(0.75e-3/(10*c*c)))
print('range hbar/(m c) of a quantum with the energy of a 25 kHz mode: %.0f m; of 1 eV: %.2e m'%(c/(2*np.pi*25e3), hb*c/1.602176634e-19))
print('f for G=1/(4 pi f^2): %.3e GeV'%(np.sqrt(hb*c/(4*np.pi*G))*c*c/1.602176634e-10*1))
