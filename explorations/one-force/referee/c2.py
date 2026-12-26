import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
# 1: spherical eps
fits={'disc':(.661,1.79,-24.54),'ell':(.089,.47,-24.25)}
def dev(rho,f):  # 1-eps, accurate
    e0,Q,lc=fits[f]; x=Q*np.log(np.maximum(rho,1e-300)/10**lc); return (1-e0)/(1+np.exp(np.minimum(2*x,700)))
rs=9.58
for f in fits:
    for nm,dS,dE in (('full',1e-22*rs**-1.3,1e-22),('tenth',1e-23*rs**-1.3,1e-22),('x3',3e-22*rs**-1.3,3e-22),('wind only',0,0)):
        rS=dS+1e-23/rs**2; rE=dE+1e-23
        dSS,dEE=dev(rS,f),dev(rE,f); h=1e-4
        s=-(np.log(1-dev(1e-22*(rs*(1+h))**-1.3*dS/(1e-22*rs**-1.3+1e-99)+1e-23/(rs*(1+h))**2,f))-np.log(1-dSS))/h
        print(f,nm,'1-eps Sat %.2e Earth %.2e  pull ratio-1 = %.2e; dln g extra slope %.2e -> precession %.2e mas/yr'%(dSS,dEE,(1-dEE)/(1-dSS)-1,-s,np.pi*s/29.46*206264806))
# log10 reading
e0,Q,lc=fits['disc']; 
for nm,rS in(('full',1e-22*rs**-1.3+1.1e-25),): x=Q*(np.log10(rS)-lc); print('log10 reading disc 1-eps',(1-e0)/(1+np.exp(2*x)))
print('slope limit Saturn 4.7e-3 mas/yr ->',4.7e-3*29.46/206264806/np.pi,' Mars 3.7e-4 ->',3.7e-4*1.881/206264806/np.pi)
# 2: self-force: sphere eps=1 radius a mass Ms in medium eps=1-delta(r): check l=1 ODE numerically
from scipy.integrate import solve_bvp
g=1e-3 # weak gradient, units a=1,GM=1 ; phi1=F(r)cos: F''+2F'/r-2F/r^2 = -g*H(r)/r^2 * smooth
N=4000; lr=np.linspace(np.log(1e-2),np.log(1e4),N); r=np.exp(lr); h=lr[1]-lr[0]
sm=lambda r:.5*(1+np.tanh((r-1)/.01))
gz=lambda r: g*r*sm(r)   # delta-eps amplitude of cos term
# div(grad F cos)= -div(deps grad phi0), phi0=-1/r, grad=1/r^2: rhs=-(1/r^2)d/dr(deps)  
A=np.zeros((3,N)); b=np.zeros(N)
A[1]=-2/h**2-2; A[0,1:]=(1/h**2+1/(2*h)); A[2,:-1]=(1/h**2-1/(2*h))
rh=np.linspace(0,0,0); d=np.gradient(gz(r),r); b=-d  # multiplied by r^2
A[1,0]=-1/h-1 ;A[0,1]=1/h; b[0]=0  # F~r  -> F'=F/lr
A[1,-1]=1;A[2,-2]=-1;b[-1]=0
from scipy.linalg import solve_banded
F=solve_banded((1,1),A,b); print('self-force coefficient numeric (theory 2/3):',(F/r)[200:210].mean()/g)
Ms=2.857e-4; a=6.03e4/1.496e8
print('self/solar per unit dln eps/dlnr: a=1Rs %.2f, a=10Rs %.2f, a=20Rs %.2f'%tuple(2/3*Ms*rs/(a*k) for k in(1,10,20)))
