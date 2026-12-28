"""F1 for the blurred source and detector: rms over detector times of (average of the rule - true wave) / rms of true wave."""
import numpy as np, sys
from blur import run
T=float(sys.argv[1])
print(f"Tmax={T:g}. windows: detector 4..T/2 (before the switch), last 4/M. columns: early late, for frozen | step-by-step | fixed reference")
for case in ('const','switch','drift'):
    prev=None
    for ell in (1,.7071,.5,.3536,.25,.1768):
        Td,r=run(ell,T,case,.05 if ell>.3 else .04); e=(Td>=4)&(Td<=T/2); l=Td>=T-4
        f=lambda k,w:np.sqrt(np.mean((r[k]-r[0])[w]**2)/np.mean(r[0][w]**2))
        s="" if prev is None else "  late error fell by %.2f per halving of density^(-1/4)*sqrt2"%(prev/f(1,l)); prev=f(1,l)
        print(f"{case:6s} Ml={ell:6.4f} rho={ell**-4:7.1f} | {f(1,e):.4f} {f(1,l):.4f} | {f(2,e):8.3f} {f(2,l):8.3f} | {f(3,e):.4f} {f(3,l):.4f}{s}",flush=True)
