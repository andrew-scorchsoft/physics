"""Largest T0 (flat duration of a 60-point interval, c/H0 units) for which the rule's strength is within 1% / 3% of 1 at that T0 and below."""
import importlib.util,numpy as np
from scipy.optimize import brentq
def imp(n,f):
    sp=importlib.util.spec_from_file_location(n,f);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);return m
bt=imp("bt","blind-thin.py");bk=imp("bk","blind-thick.py")
c=bt.Cosmo(.315);H=14.51
for z in (.5,1,2,3):
    D=c.dist(z)
    for conv in 'rty':
        smax={'t':.97*D*D,'r':min(2.85**2-D*D,2.5*D*D,4.),'y':min(2.85**2-D*D,2.5*D*D,4.,(D+.5)**2-D*D)}[conv]
        cv=bk.curve(c.a,D,smax,conv); f=lambda t:bk.strength(cv,24*60/np.pi/t**4,smax=smax)[1]
        ts=np.linspace(.01,.6,60); v=np.array([f(t) for t in ts]); lim=bt.frw(c.ray(z))[1]
        s2=(f(.03)-lim)/.03**2; out="z=%g conv %s limit %.5f  d(strength)/dT0^2=%.3f"%(z,conv,lim,s2)
        for tol in (.01,.03):
            bad=np.where((abs(v-1)>tol)|np.isnan(v))[0]; i=bad[0]
            if i==0: out+=" | %g%%: never (limit misses)"%(100*tol); continue
            if np.isnan(v[i]): out+=" | %g%%: ok to T0 at least=%.3f (range end)"%(100*tol,ts[i-1]); continue
            t=brentq(lambda x:abs(f(x)-1)-tol,ts[i-1],ts[i]); out+=" | %g%%: T0<%.3f (%.2f Gyr), T0/D=%.3f"%(100*tol,t,t*H,t/D)
        print(out)
f=lambda z:bt.frw(c.ray(z))[1]
print("rule limit 0.99 at z=%.3f, 0.97 at z=%.3f, 0.95 at z=%.3f"%tuple(brentq(lambda z:f(z)-x,.8,4) for x in(.99,.97,.95)))
