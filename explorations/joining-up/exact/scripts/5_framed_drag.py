"""Drag of the pusher is inside the end-to-end response. Two checks.
A. A cell of the generalised free field (script 3) with species 2 also losing amplitude at rate D(gamma) per unit lab time.
B. The blind solver's exact Gaussian model 5C: end-to-end response and occupation, from exact propagation."""
import numpy as np
from scipy.linalg import expm
from math import pi
print("A. |r(gamma)| = max over start times of |int exp(-D(t-t_i)) A(t) dt|, A = the cell's response per unit lab time,")
print("   A(t) = (1/gamma) A_0(t/gamma), A_0 a unit Gaussian of width 1/m.")
x=np.linspace(-8,8,400001); A0=np.exp(-x*x/2)/np.sqrt(2*pi); dx=x[1]-x[0]
def r(D,g):       # own-frame time x, lab time g x
    e=np.exp(D*g*x); cum=(np.cumsum((A0*np.exp(-D*g*(x-0)))[::-1])*dx)[::-1]    # int_{x_i}^inf exp(-Dg x)A0
    return np.max(cum*np.exp(np.clip(D*g*x,-700,700)))
print("   gamma    no drag   relativistic drag .5/gamma   framed .5   framed .5 gamma     |r|^2 power of gamma (last two)")
prev=None
for g in (1,4,16,64,256):
    v=[r(0,g),r(.5/g,g),r(.5,g) if g*.5*8<600 else 1/(.5*g)*A0.max(),r(.5*g,g) if .5*g*g*8<600 else A0.max()/(.5*g*g)]
    s="" if prev is None else "   ".join(f"{-2*np.log(a/b)/np.log(4):.2f}" for a,b in zip(v[2:],prev[2:])); prev=v
    print(f"   {g:5d}   {v[0]:.4f}      {v[1]:.4f}                  {v[2]:.5f}     {v[3]:.6f}            {s}")
print("   A finite rate needs a power of at least d-1: 0, 1, 2 in 1, 2, 3 space dimensions (Theorem 3).")
print("   A constant framed drag gives 2: enough in 1 and 2 dimensions, on the edge in 3.")
m1,m2,gc,gam=1.,1.7,.3,.5
def model(k):
    E1,E2=np.hypot(k,m1),np.hypot(k,m2);D22=gam*E2;D11=gc*gc/(4*D22)
    A=np.array([[0,1,0,0],[-E1**2,0,-gc,0],[0,0,-gam,1],[0,0,-E2**2,-gam]],float); return E1,E2,A,np.diag([0,D11,gam/E2,gam*E2+D22])
print("\nB. Model 5C, per momentum: n(vac) >= |a2 -> a1|^2 (needs PPT) and >= |a2^+ -> a1|^2, at time t")
print("     k      t     n(vac)      |a2->a1|^2   |a2+->a1|^2   |a2->a1| E^(1)")
for t in (2.,20.):
  for k in (0,3,30,300):
    E1,E2,A,D=model(k); N=int(4000*max(1,E1*t/200)); dt=t/N
    M=np.block([[-A,D],[np.zeros((4,4)),A.T]])*dt; X=expm(M);F=X[4:,4:].T;Q=F@X[:4,4:]
    Ft,Qt,Fp,Qp,n=np.eye(4),np.zeros((4,4)),F,Q,N
    while n:
        if n&1: Qt=Fp@Qt@Fp.T+Qp;Ft=Fp@Ft
        Qp=Fp@Qp@Fp.T+Qp;Fp=Fp@Fp;n>>=1
    S=Ft@np.diag([1/(2*E1),E1/2,1/(2*E2),E2/2])@Ft.T+Qt; nv=(S[1,1]/E1+E1*S[0,0]-1)/2
    B=Ft[:2,2:]; row=np.array([np.sqrt(E1/2),1j/np.sqrt(2*E1)])@B   # a1 = row.(phi2,pi2)
    u=row@np.array([1,-1j*E2])/np.sqrt(2*E2); v=row@np.array([1,1j*E2])/np.sqrt(2*E2)
    print(f"   {k:4d}   {t:4.0f}   {nv:.4e}   {abs(u)**2:.4e}   {abs(v)**2:.4e}   {abs(u)*E1:.4e}   {'ok' if nv>=max(abs(u),abs(v))**2 else 'BROKEN'}")
