from G import rows,TdS; import numpy as np
from scipy.interpolate import PchipInterpolator as PC
F=rows('F1.log'); r=np.array([f[3] for f in F]); T=np.array([f[2] for f in F]); o=np.argsort(r); r,T=r[o],T[o]; s=PC(np.pi*r*r,T); 
for x in r: print('r %.4f T %.5f  G-G(Tc) %.6f'%(x,s(np.pi*x*x),-s.integrate(np.pi*x*x,np.pi*r[-1]**2)))
D=rows('D1.log'); D=[(d[2],d[3]) for d in D if d[3]<=.2367]; print('D1: G(Tc)-G(T=0) ~ %.6f'%abs(TdS(*zip(*D))))
