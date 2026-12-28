# T=0 planar state at the same Delta, q: Lifshitz inside, sourceless scalar outside. ds2=-e^{2A}dt2+dr2+e^{2B}dx2, A_t=e^A p, E=orthonormal field
import numpy as np, sys
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def rhs(m2,q2):
    def f(r,y):
        a,b,E,p,ph,dp=y[:6]; s=ph*ph
        return np.array([-a*a-2*a*b+3+E*E-2*m2*s+4*q2*p*p*s, -a*b-2*b*b+3-E*E-2*m2*s, -2*b*E+2*q2*s*p, E-a*p, dp, -(a+2*b)*dp+(m2-q2*p*p)*ph, a, b][:len(y)])
    return f
def con(y,m2,q2): a,b,E,p,ph,dp=y[:6]; return 2*a*b+b*b-(3-E*E-2*m2*ph**2+2*q2*p*p*ph**2+2*dp**2)
def run(rat,Dl=8.,verb=True):
    m2=Dl*(Dl-3); q2=(rat*Dl)**2; al2=m2/q2; ze=1/(1-2*al2); L=np.sqrt((ze+1)*(ze+2)/6); y0=np.array([ze/L,1/L,np.sqrt(al2)*ze/L,np.sqrt(al2),np.sqrt(ze/q2)/L,0.]); f=rhs(m2,q2)
    J=np.array([(f(0,y0+1e-6*e)-f(0,y0-1e-6*e))/2e-6 for e in np.eye(6)]).T; w,V=np.linalg.eig(J); g=np.array([(con(y0+1e-6*e,m2,q2)-con(y0-1e-6*e,m2,q2))/2e-6 for e in np.eye(6)])
    if verb:
        print('q/qW',rat,'zeta %.4f L2 %.3f fixed pt residual %.1e'%(ze,L*L,np.abs(f(0,y0)).max()))
        for i in range(6): print('   mode %s in units 1/L: %s constraint %.1e'%(np.round(w[i],4),np.round(w[i]*L,4),abs(g@V[:,i])))
    ok=[i for i in range(6) if w[i].real>1e-6 and abs(g@V[:,i])<1e-5]; return m2,q2,ze,L,y0,f,[(w[i],V[:,i]) for i in ok]
def shoot(par,c,s,eps=1e-4,rm=60.,full=False):
    m2,q2,ze,L,y0,f,md=par; (w1,v1),(w2,v2)=md[:2]
    if abs(w1.imag)>1e-9: v=(np.exp(1j*c)*v1).real; d=eps*v/np.abs(v).max()
    else:
        d=eps*(np.cos(c)*v1.real/np.abs(v1).max()+np.sin(c)*v2.real/np.abs(v2).max())
    y=np.r_[y0+d,0.,0.]; ev=lambda r,y:abs(y[4])-3.; ev.terminal=True
    # stop when the geometry is AdS4 to 1e-?; scalar source shows as growth e^{5r}
    S=solve_ivp(f,(0,rm*L),y,method='DOP853',rtol=1e-11,atol=1e-14,events=[ev,lambda r,y:y[1]-.0],dense_output=full,max_step=.5); return S
