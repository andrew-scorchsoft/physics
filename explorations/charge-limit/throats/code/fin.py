from marg2 import xBF; import numpy as np
from scipy.optimize import brentq
W={4:(.78028,[.785,.79,.8,.81,.82,.825,.828]),5:(.8578,[.86,.88,.9,.92,.94,.95]),6:(.9485,[.95,.96,.98,1,1.02,1.03,1.04]),7:(1.0209,[1.04,1.06,1.08,1.09]),8:(1.066,[1.08,1.1,1.12,1.13]),10:(1.1254,[1.14,1.16,1.18,1.19]),12:(1.1634,[1.18,1.2,1.22,1.23])}
for D,(xm,xs) in W.items():
    xi=np.sqrt(2-6/D+3/D**2);m2=D*(D-3)
    rs=np.geomspace(.05,50,4000);rm=rs[np.argmin(xBF(rs,D))] if D>3 else 0
    f=lambda x:brentq(lambda r:xBF(r,D)-x,rm,1e5)
    print(D,'x_inf=%.6f BF-line min at r=%.4f x=%.6f'%(xi,rm,xBF(rm,D)),['%.3f: %.6f'%(x,f(x)) for x in xs],'asym ratio at x_inf(1-1e-4): %.5f'%(f(xi*(1-1e-4))/np.sqrt(m2/(3*D*D*(xi**2-(xi*(1-1e-4))**2)))))
