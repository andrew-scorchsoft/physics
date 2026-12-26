"""Direct integration of the coupled scalar / even-gravity equations at first order in alpha.
No WKB eigenvalue expansion. Eigenphases are read off against GR phase functions.
"""
import numpy as np
from scipy.integrate import solve_ivp, quad
from sgb_delay import *

def V21(x, J, w):
    L=np.log1p(3/((J-2)*x)); D=((J-2)*x+3)**2
    return (2*A0(x)*(x+2)/x**3*w*w + A0(x)/(162*x**7*D)*(
        -6*(J-2)**2*(8*J**3-12*J**2-21*J+53)*x**5+162*(J-2)**2*(3*J*J-7*J+1)*x**4
        +9*(356*J**3-1971*J**2+3684*J-2332)*x**3+54*(227*J*J-1211*J+1532)*x**2
        +729*(52*J-147)*x+46656)
        + 2*(2*J-7)*A0(x)/(81*x**2*D)*(-J*J+J+2)**2*(2*(J-2)*x+3)*L)

def mixes(kind):
    if kind=='paper': return (lambda x,J,w:V12(x,J)), V21
    return mix_eik, mix_eik

def eigen(l, w, alpha, kind='eik', R=60., n=4000, rtol=1e-11):
    J=l*(l+1.0); m12,m21=mixes(kind)
    xp=max(xmax(Vp,J)[0],xmax(V0,J)[0])
    def rhs(x,y):
        a=A0(x); u=y.reshape(4,2)          # psi (2 rows), dpsi/dr* (2 rows); columns = 2 solutions
        W=np.array([[Vp(x,J)-w*w, alpha*m12(x,J,w)],[alpha*m21(x,J,w), V0(x,J)-w*w]])
        return np.vstack([u[2:], W@u[:2]]).ravel()/a
    k=[np.sqrt(V(xp,J)-w*w) for V in (Vp,V0)]
    y0=np.array([[1,0],[0,1],[k[0],0],[0,k[1]]],float).ravel()*1e-8
    # piecewise, re-orthogonalising inside the barrier so both solutions stay independent
    xt=max(turning(V,J,w) for V in (Vp,V0))
    xs=np.linspace(xp,xt,40); y=y0
    for a,b in zip(xs[:-1],xs[1:]):
        y=solve_ivp(rhs,(a,b),y,method='DOP853',rtol=rtol,atol=1e-30).y[:,-1]
        u=y.reshape(4,2); u=u@np.linalg.inv(u[:2]); y=u.ravel()
    y=solve_ivp(rhs,(xt,R),y,method='DOP853',rtol=rtol,atol=1e-14).y[:,-1].reshape(4,2)
    M=[]
    for i,V in enumerate((Vp,V0)):
        q=np.sqrt(w*w-V(R,J)); t=turning(V,J,w)
        f=lambda s:2*s*np.sqrt(max(w*w-V(t+s*s,J),0))/A0(t+s*s)
        S=np.sqrt(R-t); ph=quad(f,0,S/8,epsrel=1e-13,epsabs=1e-12,limit=400)[0]+quad(f,S/8,S,epsrel=1e-13,epsabs=1e-12,limit=400)[0]-np.pi/4
        h=1e-5; dq=(np.sqrt(w*w-V(R+h,J))-np.sqrt(w*w-V(R-h,J)))/(2*h)*A0(R)
        p=y[i]*np.sqrt(q); dp=(y[i+2]/q+y[i]*dq/(2*q*q))*np.sqrt(q)
        M.append((p*np.cos(ph)-dp*np.sin(ph), p*np.sin(ph)+dp*np.cos(ph)))
    a=np.array([M[0][0],M[1][0]]); b=np.array([M[0][1],M[1][1]])
    K=-b@np.linalg.inv(a)                  # psi ~ cos(phase + delta) -> tan(delta)
    return np.sort(np.arctan(np.linalg.eigvals(K).real))

def wdT(l, gamma, alpha, kind='eik', h=2e-3):
    J=l*(l+1.0); w=np.sqrt(gamma*xmax(V0,J)[1])
    e=lambda s:2*(eigen(l,w*(1+s*h),alpha,kind)-eigen(l,w*(1+s*h),0.,kind))
    d=(e(-2)-8*e(-1)+8*e(1)-e(2))/(12*h)
    return w/2, d
