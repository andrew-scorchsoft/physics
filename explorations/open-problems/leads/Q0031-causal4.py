# independent check: mpmath, direct K1 integral, exact constraints, zero count via big closed contour; and grid minimum
import mpmath as mp, numpy as np
mp.mp.dps=25; C=mp.pi/24; N=5
b=[mp.mpf(s) for s in("1.43897449","-15.6945855")]
# solve last four from the paper's equations (32a),(32c), D=4
f=lambda n,k: mp.gamma(n+mp.mpf(k+1)/2)/mp.factorial(n)
A=mp.matrix(4,4); r=mp.matrix(4,1)
rhs=[0,0,0,2*(-1)*2/mp.pi*16*C**(mp.mpf(3)/2)]
def row(i,n): return f(n,i) if i<3 else mp.gamma(n+mp.mpf(3)/2)*mp.digamma(n+mp.mpf(3)/2)/mp.factorial(n)
for i in range(4):
    for j in range(4): A[i,j]=row(i,2+j)
    r[i]=rhs[i]-sum(b[n]*row(i,n) for n in range(2))
sol=mp.lu_solve(A,r); b+=list(sol)
a=-(2*mp.pi/(16*C))*sum(b[n]*mp.digamma(n+1) for n in range(6))
print('a',mp.nstr(a,8),'b',[mp.nstr(t,8) for t in b])
def F(s): v=C*s**4; return mp.exp(-v)*sum(b[n]*v**n/mp.factorial(n) for n in range(6))
nodes=mp.linspace(0,4.6,9)
def g(Z): z=mp.sqrt(Z); return a+4*mp.pi/z*mp.quad(lambda s:s*s*F(s)*mp.besselk(1,z*s),nodes)
print([mp.nstr(g(mp.mpf(z)),8) for z in('0.001','0.01')])
mp.mp.dps=15
# upper side of cut
xs=np.concatenate([np.geomspace(1e-3,1,12),np.linspace(1.3,60,110),np.linspace(61,300,30)])
ph=np.unwrap([float(mp.arg(g(mp.mpc(-q,1e-12)))) for q in xs]); print('zeros',(ph[0]-ph[-1])/np.pi-1,'max step',np.abs(np.diff(ph)).max())
