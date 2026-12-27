# how small can the throat get as the central field grows?  range of r on the whole family
import sys; av=sys.argv[:]; sys.argv=['x','8','1']
from zero2 import *
D,q=float(av[1]),float(av[2]); print('D',D,'q/qW',q,'marginal radii',rBF(D,q*D)); g=None
for f0 in map(float,av[3:]):
    # wide A0 scan on log grid
    A=np.geomspace(0.05,60,110) if g is None else g*np.linspace(.6,2.2,60)
    try: o=meas(D,q,f0,A)
    except Exception as e: print(f0,'err',e); continue
    if o is None: print(f0,'none',flush=True); continue
    g=o['A0'] if o['gmin']<1e-3 else None; print('f0=%.3f A0=%.4f r=%.4f gmin=%.1e nu2=%.3f nodes=%d'%(f0,o['A0'],o['r'],o['gmin'],o['nu2'],o['nodes']),flush=True)
