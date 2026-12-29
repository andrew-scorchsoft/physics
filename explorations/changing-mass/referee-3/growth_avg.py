"""How the averaged rule's error grows with time, detector at T, switch at 0.75 T (before the light cones' meeting sphere leaves)."""
import modes
from sender import both
from modes import *
h=.05; m=2**.5
for fix in (False,True):
    modes.FIX=fix
    for rho in (1,16,256):
        for T in (12,20,28,40,60):
            ts=round(.75*T); G=solve(Switch(ts),T+2.5,1.,h=h,nq=300)[2]; F,S=both(T+2.5,ts,rho,nq=300); i=np.argmin(abs(np.arange(len(F))*h-(T+2.2)))
            print('scaled' if fix else 'asis',rho,T,f"err={amp(F-G,h,m,i):.2e} sig={amp(G,h,m,i):.2e} ratio={amp(F-G,h,m,i)/amp(G,h,m,i):.3f}",flush=True)
