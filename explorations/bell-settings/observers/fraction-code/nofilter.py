import numpy as np
from math import pi
K=np.arange(1,2001,2.); fk2=8/pi**2/K**2      # sum over +-k folded
g=np.linspace(-6,6,2001); wg=np.exp(-g*g/2); wg/=wg.sum()
best=(0,)
for H in np.linspace(0.1,3,59):
    Euh=np.array([(fk2*np.exp(-(k*K)**2*H*H/2)).sum() for k in K])   # E_hbar1 sum_l f_l^2 cos(k l hbar1)
    for s2 in np.linspace(0.01,3,120):
        phx=np.exp(-s2*K*K/2)
        phz=np.array([(wg*np.exp(-(H*g)**2/(4*s2)*k*k/2)).sum() for k in K])
        val=0
        for ph in (phx,phz):
            r=(fk2*ph).sum(); u=(fk2*ph*Euh).sum(); val+=(9*r-u)/8
        if val>best[0]: best=(val,H,s2)
print("best no-filter value (c=0): %.4f at H=%.2f sigma^2=%.2f"%best)
