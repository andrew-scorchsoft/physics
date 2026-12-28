import sys,numpy as np
from anal import load
from ends import guess_min,rM,modes
from scipy.optimize import least_squares
q=float(sys.argv[1]); a=np.vstack([load(f) for f in sys.argv[2:]]); a=a[np.argsort(-a[:,5])]
L=-np.log(a[:,5]); r=np.array([rM(M) for M in a[:,2]]); rb=guess_min(q)/1.002
for lo in np.arange(6,L.max()-1,2.5):
    m=(L>=lo)&(L<lo+3); 
    if m.sum()<4: continue
    s,c=np.polyfit(L[m],(rb-r[m])**-.5,1); print('L %.1f-%.1f  r %.5f  slope of (rBF-r)^-1/2 : %.4f'%(lo,lo+3,r[m][-1],s))
C=max((2-modes(q,rb*(1+e))[1])**2/(rb*e) for e in(1e-5,)); print('rBF',rb,'theory sqrt(C)/2pi=%.4f  /4pi=%.4f'%(np.sqrt(C)/2/np.pi,np.sqrt(C)/4/np.pi))
for lo in (10,13,15):
    m=L>lo
    if m.sum()<8: continue
    f=least_squares(lambda p:p[0]-1/(p[1]+p[2]*(L[m]-lo))**2-r[m],[rb,3,.3],x_scale=[.01,1,.1],xtol=1e-15,ftol=1e-15); print('free fit L>%g r*=%.5f slope %.4f rms %.1e M* %.3f'%(lo,f.x[0],f.x[2],np.sqrt(np.mean(f.fun**2)),10*(f.x[0]+2*f.x[0]**3)))
    f=least_squares(lambda p:p[0]-p[1]*np.exp(-p[2]*(L[m]-lo))-r[m],[rb,.02,.2],x_scale=[.01,.01,.1],xtol=1e-15,ftol=1e-15); print('   power fit r*=%.5f p %.3f rms %.1e'%(f.x[0],f.x[2],np.sqrt(np.mean(f.fun**2))))
