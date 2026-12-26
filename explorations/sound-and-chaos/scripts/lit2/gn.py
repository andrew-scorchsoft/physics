# Sourced flow U=-12 cosh(phi/2), n=3 (Delta=3, source J: phi~J b). cs^2 vs Gubser-Nellore adiabatic (18)=1/3-U'^2/(2U^2)=(1-u_h)/3, and vB vs bounds
import numpy as np, dt
g=.5
dt.U=lambda p:-12*np.cosh(g*p); dt.U1=lambda p:-12*g*np.sinh(g*p)
U,U1,n=dt.U,dt.U1,3
def J(ph):
    s=dt.shoot(ph)[4]; 
    def j(L): y=s.sol(L); return (3*y[0]-y[1])/(2*np.exp(L))   # phi=J b + c b^3 (+log)
    return j(-9.),np.exp(s.sol(-13.)[2])
print("phi_h  cs2      (18)=(1-u_h)/3   2n vB^2/(2n)=vB2   (n-1)/2n+cs2   (U)    (1+cs2)/2")
for ph in [.2,.5,1,1.5,2,3,4,6]:
    h=1e-3; A=[J(ph+k*h) for k in(-1,0,1)]
    # J fixed: bh=J1; T ∝ |U_h| q0 / bh
    lb=[np.log(a[0]) for a in A]; lT=[np.log(abs(U(ph+k*h))*a[1])-np.log(a[0]) for k,a in zip((-1,0,1),A)]
    cs=(lT[2]-lT[0])/(-n*(lb[2]-lb[0]))
    vb=abs(U(ph))/n/(2*n)                     # R=C_h b_h^d/q_h with bh=1: |R_l|=|U_h|/(n q_h)... in q_h=1 units
    a=(1-n*cs)/(n+1); 
    # neutral vB^2 = b_h^d/(2n q_h int b^n/q)
    s=dt.shoot(ph)[4]; L=np.linspace(-13,-1e-6,40001); I=np.trapezoid(np.exp((n+1)*L-s.sol(L)[2]),L)
    vb=1/(2*n*I)
    S=1-cs; a=(n*S-(n-1))/(n+1)
    print("%4.1f %9.6f %9.6f   %9.6f   %9.6f  %9.6f  %9.6f"%(ph,cs,(1-U1(ph)**2*n/(2*U(ph)**2))/3,vb,(n-1)/(2*n)+cs,(n+1)/(2*n)*np.exp(-2*a/(1-a)),(1+cs)/2))
