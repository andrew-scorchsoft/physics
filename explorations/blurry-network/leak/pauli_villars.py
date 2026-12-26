"""Exactly invariant softening at mass Mr (Pauli-Villars partner loop subtracted),
with a preferred-frame cutoff f(|k|/K) far above it.  Leak = xi(m->0)-xi(Mr)."""
from collins import *
u = 6*np.pi**2
for n in ('exp(-x^2)', 'exp(-x^4)'):
    print(n, 'leak left, units g^2/6pi^2')
    for M in (3., 1., .3, .1, .03, .01):
        left = formula(n)*u-xi_fd(n, M)*u
        print(f'  Mr/K={M:5.2f}  left={left:.5f}  left/(Mr/K)^2={left/M**2:.3f}  +ln: {left/M**2/np.log(1/M) if M<1 else 0:.3f}')
