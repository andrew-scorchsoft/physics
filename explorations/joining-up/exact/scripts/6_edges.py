"""Does the count rest on switching the law on and off? Compare two laws from script 3's exact formula, sharp slab:
 A. species 2 has a spread of masses covering m (real particles respond: a steady law)
 B. species 2 has one mass m_2 = 1.7 m (species 1's field responds, but no real particle matches)."""
import numpy as np
exec(open('3_all_assumptions_hold.py').read().split('print("1. n(k)')[0])
def nB(k,T,m2=1.7):
    E=np.hypot(k,1);E2=np.hypot(k,m2); chi=lambda w:T*np.sinc(w*T/2/pi)
    return c*c/(4*E*E2)*(chi(E-E2)**2+chi(E+E2)**2)
print("Occupation at fixed momentum as the run gets longer (B averaged over a band of T, since it oscillates)")
print("    T     A, k=1    A, k=10     B, k=1    B, k=10")
for T in (10,40,160,640,2560):
    b=lambda k: np.mean([nB(k,x) for x in np.linspace(T,2*T,3001)])
    print(f" {T:5d}   {n(1,T):.4f}    {n(10,T):.4f}     {b(1):.5f}   {b(10):.5f}")
print("Density with |k|<T, in 3 dimensions, over T^3")
for T in (40,160,640):
    ks=(np.arange(600)+.5)*T/600; print(f" {T:5d}   A {np.sum([n(x,T)*x*x for x in ks])*T/600/(2*pi**2)/T**3:.3e}   B {np.sum([nB(x,T)*x*x for x in ks])*T/600/(2*pi**2)/T**3:.3e}")
print("B makes no steady glow at any momentum. Yet its total also grows as T^3, all of it from switching on and off,")
print("in modes with E up to T. So the total after a run is not enough to show a steady glow. Theorem 2(b) deals with this.")
