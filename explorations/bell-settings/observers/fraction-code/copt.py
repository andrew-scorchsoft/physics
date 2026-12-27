import numpy as np
from math import pi, sqrt, erf, exp, log, lgamma
beta=(2/pi)**1.5
def Pint(a,b): return erf(b/sqrt(2))-erf(a/sqrt(2))   # P(a<=|g|<=b)
def side(l,a):
    if l==2: return erf(a/sqrt(2))
    y=np.linspace(0,a,20001); dy=y[1]-y[0]; hn=sqrt(2/pi)*np.exp(-y**2/2); d=hn.copy()
    for _ in range(l-2): d=np.convolve(d,hn)[:len(y)]*dy
    return np.trapezoid(d,y)
def simplex(l,a): return (2/pi)**((l-1)/2)*a**(l-1)/exp(lgamma(l))*exp(-a*a/2)
for l in (2,3):
    best=(0,); bestS=(0,)
    for H in np.linspace(0.3,3,271):
        for k0 in np.linspace(0.002,0.12,119):
            gain=0.25-2.25*beta*sqrt(k0/2)
            if gain<=0: continue
            pk=l*Pint(2/H,(2*pi-2)/H)
            for which,sf in (('exact',side(l,k0/H)) , ('simplex',simplex(l,k0/H))):
                p=pk*sf; c=p*gain/(2*2.25*beta*l**0.25*sqrt(2*H))
                if which=='exact' and c>best[0]: best=(c,H,k0,p)
                if which=='simplex' and c>bestS[0]: bestS=(c,H,k0,p)
    print(l,"exact side factor: c_l=%.3g at H=%.2f k0=%.3f p=%.3g"%best, " | simplex: c_l=%.3g at H=%.2f k0=%.3f p=%.3g"%bestS)
