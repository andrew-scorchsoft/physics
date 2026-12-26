# Is n cs^2 <= 1-<u> (i.e. vB^2>=(1+cs^2)/2) true for every stable neutral sourced flow?  Uses n cs^2 = 1+min E[zeta]/(n C_h)
import numpy as np
from scipy.linalg import solve_banded
def run(n,u,N=20000):
    d=n+1; b=np.linspace(0,1,N+1); U=u(b); g=np.concatenate([[0],np.cumsum((U[1:]+U[:-1])/2/((b[1:]+b[:-1])/2)*np.diff(b))]); q=np.exp(g)
    y=b**n/q; F=np.concatenate([[0],np.cumsum((y[1:]+y[:-1])/2*np.diff(b))]); Ch=1/F[-1]; f=1-Ch*F
    vB2=Ch/q[-1]/(2*n)
    m=(b[1:]+b[:-1])/2; um=(U[1:]+U[:-1])/2; qm=(q[1:]+q[:-1])/2; fm=(f[1:]+f[:-1])/2; dx=np.diff(b)
    kin=2*um*qm*fm/m**n/Ch/dx; pot=-np.diff(U)
    D=np.zeros(N+1);O=pot/6-kin; D[:-1]+=pot/3+kin; D[1:]+=pot/3+kin
    ab=np.zeros((3,N)); ab[1]=D[1:];ab[0,1:]=O[1:];ab[2,:-1]=O[1:]; r=np.zeros(N); r[0]=-O[0]; z=solve_banded((1,1),ab,r)
    E=D[0]+O[0]*z[0]; p=ab[1,0];neg=int(p<0)
    for i in range(1,N): p=ab[1,i]-ab[0,i]**2/p; neg+=p<0
    cs2=(1+E)/n; avg=d-2*n*vB2; mm=np.sum(um*(f[:-1]-f[1:]))
    return vB2,cs2,neg,avg,mm,z.min()
print('n  A   c   w  eps | vB2 cs2 neg | (1+cs2)/2  (n-1)/2n+cs2 | <u> check  ratio (1-n cs2)/<u>')
for n in (2,3):
  for A,c,w,eps in [(0,0,1,.3),(.3,.5,.1,.02),(.3,.4,.05,.005),(1.,.4,.05,.02),(.3,.3,.03,.001),(3.,.3,.03,.01),(1.,.25,.02,.001),(1.,.15,.01,1e-4)]:
    u=lambda b:A*np.exp(-((b-c)/w)**2)*b/(c+1e-9)*(A>0)+eps*b**2
    v,cs,neg,a,mm,zm=run(n,u); print(n,A,c,w,eps,'| %.5f %.5f %d | %.5f %.5f | %.5f %.5f  %.4f %s'%(v,cs,neg,(1+cs)/2,(n-1)/(2*n)+cs,a,mm,(1-n*cs)/a,'(1+cs2)/2 FAILS' if v<(1+cs)/2-1e-6 else ''))
