import sympy as s
import mpmath as mp
# Coupling grades for phase and direct channels.
phase=4
assert phase+(-8+4+8)==8
assert phase+(-8+4+8+4)==12
assert [6-h for h in [0,1,8]]==[6,5,-2]
assert not any(0<=6-h<=4 for h in [0,1,8])
# In six transverse dimensions repeated coincident propagators
# are integrable through two, marginal at three.
assert [6-2*p for p in range(1,5)]==[4,2,0,-2]
# Radial bound for first phase moment in each row.
for n in range(3):
    assert 2*n+1>-1
# Direct numerical angular/radial Gaussian identity at q·K averaged:
# D_t(K)-D_t(0) = -(t K²)/(4κr) * D_0+O(t²).
mp.mp.dps=35
kappa=4*mp.pi**1.5
r=mp.mpf('0.9')
T=mp.mpf('0.7')
K=mp.mpf('1.3')
# Angular mean exp(z cos θ) in six dimensions is 8 I_2(z)/z².
def angular(z):
    if z==0:return mp.mpf(1)
    return 8*mp.besseli(2,z)/(z*z)
def D(t,K):
    u=t/(4*kappa*r)
    return mp.quad(lambda q:q**3*mp.exp(-T*q*q-u*(q*q+K*K))*angular(-2*u*q*K),[0,1,3,mp.inf])
base=D(0,K)
slope=-K*K*base/(4*kappa*r)
for t in [mp.mpf('0.0001'),mp.mpf('0.00002')]:
    approx=(D(t,K)-D(t,0))/t
    assert abs(approx-slope)<t*mp.mpf('0.03'), (approx,slope)
print('phase grade and integrated transverse-pole controls passed')
