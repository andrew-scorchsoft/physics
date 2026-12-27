import numpy as np
from scipy.optimize import brentq
l,T=1.616255e-35,13.8e9*3.15576e7*2.99792458e8; a2=1.51817**2
print("claimed: 1 rms e-fold ->",(1.2868*l*l*T)**(1/3),"m;  Sorkin form (l^2 R)^(1/3) ->",(l*l*T)**(1/3), "; with his l=1e-32 cm, R=1e28 cm:",(1e-64*1e28)**(1/3)/100,"m")
Q=lambda k:2*1.2868*l*l/k**3
print("point value, noise=signal, volume model cosh(QT)=2:",brentq(lambda x:Q(np.exp(x))*T-np.arccosh(2),-40,-25,xtol=1e-12) and np.exp(brentq(lambda x:Q(np.exp(x))*T-np.arccosh(2),-40,-25)))
for f,nm in ((1,"volume"),(4.5,"count, x4.5 variance prefactor")):
    print(nm,"point value:",np.exp(brentq(lambda x:f*(np.cosh(min(Q(np.exp(x))*T,700))-1)-1,-40,-25)))
    for L in (1e-15,5e-7,1e3):
        g=lambda x:np.log(f)+np.log(l**4*a2/(np.exp(x)**4*4*np.pi*L*Q(np.exp(x))*2))+Q(np.exp(x))*T   # eps a^2/(4 pi L Q)/lk^2 dimension: 1/length^2/(length*1/length)... see note
        # units: eps a^2 int G_reg^2 has 1/lk^? -> in lk units L->L/lk, Q->Q lk, so divide by lk^0: eps a^2/(4 pi (L/lk)(Q lk))
        r=brentq(g,-36.5,-32); print("  blurred over",L,"m: lk >",np.exp(r)," = %.0f rms e-folds"%(Q(np.exp(r))*T/2))
k=3.5e-15; print("steps of length 1/Q =",1/Q(k),"m: boost",1/Q(k)/k)
print("e-fold at lk=1e-19 m:",1e-57/(1.2868*l*l)/2.998e8/3600,"h")
