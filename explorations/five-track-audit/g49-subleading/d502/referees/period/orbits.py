"""Exponentiated gauge law. (i) rate 1+kappa(X): closes at 2pi/(1+kappa), on or off shell.
(ii) rigid + trivial symmetry of the bosonic D(-1)-D3 action S=chi^2 N + |D|^2/2, D=M+F (D eliminated): generic orbits do not close
off shell; on shell (chi=0, D=0) they close at exactly 2pi. (iii) spectator z with its own trivial term."""
import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp
sig=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
F=np.array([0,0,-1.3])
def D(w): return np.array([(w.conj()@s@w).real for s in sig])/1+F
def rhs(a,chi2,kap=0):
    def f(t,y):
        w=y[:2]+1j*y[2:]; d=D(w); v=1j*((1+kap)*w+a*(chi2*w+sum(d[i]*sig[i] for i in range(3))@w)); return np.r_[v.real,v.imag]
    return f
def ret(w,a,chi2,kap=0):
    "closest return in the window 0.5..1.5 times 2pi"
    y0=np.r_[w.real,w.imag]; t=np.linspace(np.pi,3*np.pi,200001)
    s=solve_ivp(rhs(a,chi2,kap),(0,t[-1]),y0,t_eval=t,rtol=1e-11,atol=1e-13); dist=np.linalg.norm(s.y-y0[:,None],axis=0); i=dist.argmin(); return t[i]/(2*np.pi),dist[i]
w=np.array([.9,.5+.3j]); kap=.2
print('kappa only, off shell: first return t/2pi, distance =',*np.round(ret(w,0,0,kap),4),' 1/(1+kappa) =',round(1/(1+kap),4))
print('trivial symmetry added, off shell: closest t/2pi, distance =',*np.round(ret(w,.2,.4),4))
w0=np.array([np.sqrt(1.3),0j]); print('trivial symmetry added, on shell: t/2pi, distance =',*np.round(ret(w0,.2,0),4))
d=D(w); H=.4*np.eye(2)+sum(d[i]*sig[i] for i in range(3)); ev=np.linalg.eigvalsh(np.eye(2)+.2*H)
print('spectator doublet rates at fixed X, off shell:',np.round(ev,4),' so no single period; on shell both are 1')
# bosonic identity at F=0: M.sigma w = N w
M=D(w)-F; print('F=0: |M.sigma w - N w| =',np.linalg.norm(sum(M[i]*sig[i] for i in range(3))@w-(w.conj()@w)*w))
