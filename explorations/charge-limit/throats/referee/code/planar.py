# zero-temperature planar condensate: Lifshitz interior (exists iff q^2>2m^2) -> AdS4 with no scalar source
import numpy as np, sys
from scipy.integrate import solve_ivp
def f(x,y,m2,q):
    H,H1,E,E1,b,p,F=y
    return np.array([H1-2*H, 6+2*E1**2+8*q*q*E*E*p*p/H-4*m2*p*p-2*b*H1-H1, E1-E, 2*q*q*E*p*p/H-2*b*E1,
      b-b*b-2*(F*F+q*q*E*E*p*p/H**2), F, F+(m2*p-q*q*E*E*p/H)/H-(2*b+H1/H)*F])
def con(y,m2,q):
    H,H1,E,E1,b,p,F=y
    return H*b*b+H1*b-(3-E1**2+2*H*F*F+2*q*q*E*E*p*p/H-2*m2*p*p)
def fix(m2,q):
    B=1-2*m2/q**2; k2=6/(1+3*B+2*B*B); E=np.sqrt(m2*k2)/q; p=np.sqrt(B*k2)/q
    return np.array([k2,2*k2,E,E,B,p,0.])
def modes(m2,q):
    y0=fix(m2,q); J=np.zeros((7,7)); G=np.zeros(7)
    for i in range(7):
        d=1e-6*max(1,abs(y0[i]))*np.eye(7)[i]; J[:,i]=(f(0,y0+d,m2,q)-f(0,y0-d,m2,q))/(2*np.abs(d).max()); G[i]=(con(y0+d,m2,q)-con(y0-d,m2,q))/(2*np.abs(d).max())
    w,V=np.linalg.eig(J); return y0,w,V,G
def shoot(m2,q,y0,ds,xs=40):
    e1=lambda x,y,*a:y[5]+.02; e2=lambda x,y,*a:y[5]-3*y0[5]; e3=lambda x,y,*a:y[0]-1e-6; e4=lambda x,y,*a:y[4]-1e-9
    for e in(e1,e2,e3,e4): e.terminal=True
    return solve_ivp(f,(0,xs),y0+ds,args=(m2,q),method='DOP853',rtol=1e-11,atol=1e-14,events=[e1,e2,e3,e4])
if __name__=='__main__':
    D=float(sys.argv[1]); m2=D*(D-3)
    for r in map(float,sys.argv[2:]):
        q=r*D
        if q*q<=2*m2: print(r,'no Lifshitz'); continue
        y0,w,V,G=modes(m2,q); print('q/qW',r,'z=%.3f'%(1/y0[4]),'modes',np.round(np.sort_complex(w),4),'phys',[ '%.3f:%.1e'%(w[i].real,abs(G@V[:,i])) for i in range(7) if w[i].real>1e-6])
