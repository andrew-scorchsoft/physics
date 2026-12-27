"""Does the one-mass law (section 6, m_2 = 1.7 m, zero steady rate at every momentum) obey (iii)?
One space dimension. Species 2 one quantum of mass 1.7, packet h of species 1. Cell centred on the START of the run:
the slab is t > 0 (T >> gamma t_0), so r = c |int_0^inf A(t) dt| with a slowly fading end. Boosted by gamma."""
import numpy as np
pi=np.pi; m2=1.7
def cell(gam,c=.3,p0=.5,T=None,tau=0.):
    v=np.sqrt(1-1/gam**2); q=np.linspace(-1.5,2.5,2001); dq=q[1]-q[0]; Eq=np.hypot(q,1); wd=.5
    h=np.exp(-(q-p0)**2/(2*wd**2)); h/=np.sqrt(np.sum(h*h*dq/(4*pi*Eq)))
    k=gam*(q+v*Eq); E=gam*(Eq+v*q); E2=np.hypot(k,m2); p=gam*(k-v*E2)      # own-frame momentum of species 2
    P=np.linspace(-3,4,4001); f=lambda x: np.exp(-(x-p0)**2/(2*wd**2)); nor=np.sum(f(P)**2/(4*pi*np.hypot(P,m2)))*(P[1]-P[0])
    w=E-E2; I=(np.exp(1j*w*(T-tau))-np.exp(-1j*w*tau))/(1j*w)
    return abs(c*np.sum(dq/(4*pi*Eq)*h*f(p)/(2*E2)*I)/np.sqrt(nor))
print("gamma    best response of a cell placed near the start  (T = 80 gamma, then T = 800 gamma)")
for g in (1.0001,3,10,100,1000):
    best=lambda T: max(cell(g,T=T,tau=x*g) for x in np.linspace(0,6,61)); print(f"{g:7.0f}   {best(80*g):.4f}  {best(800*g):.4f}")
