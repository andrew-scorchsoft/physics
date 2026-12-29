"""F1 for the switch, final numbers (f1_main.txt has an O(h) slip at the switch, under 4%). Error/signal over the last period."""
from sender import both
from modes import *
import modes
m=2**.5
for fix in (False,True):
  modes.FIX=fix
  for T in (12,24,40):
    for rho in (1,4,16,256,1024):
        import sender; h=sender.h=.05 if rho<100 else .025
        ts=T/2; G=solve(Switch(ts),T,1.,h=.05,nq=240)[2]; G=np.interp(np.arange(round(T/h)+1)*h,np.arange(len(G))*.05,G); F,S=both(T,ts,rho,nq=240)
        n=min(len(F),len(G)); print("link scaled " if fix else "as published",f"T={T} rho={rho} "+' '.join(f"{x:g}:{amp(F[:n]-G[:n],h,m,i)/amp(G[:n],h,m,i):.4f}" for x in (.625*T,.75*T,.875*T,T) for i in [int(round(x/h))]),flush=True)
