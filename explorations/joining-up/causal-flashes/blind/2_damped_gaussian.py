"""Exact Gaussian 1+1 example. Species 2 has preferred-frame loss (jump sqrt(2 gam) a_k: drift strictly causal,
(d_t+gam)^2 - d_x^2 + m2^2, vacuum stationary). phi_2 is weakly measured with local record and phi_1 is driven
by -g*record: (box+m1^2) phi_1 = -g phi_2 (actual field), D11*D22 >= g^2/4.
Per momentum k: x=(phi1,pi1,phi2,pi2), dS/dt = A S + S A^T + D."""
import numpy as np
from scipy.linalg import expm, solve_continuous_lyapunov
from scipy.integrate import quad
m1,m2,g=1.0,1.7,0.3
J2=np.array([[0,1],[-1,0.]]); Om=np.block([[J2,0*J2],[0*J2,J2]]); Omt=np.block([[-J2,0*J2],[0*J2,J2]])
def model(k,gam,D22):
    E1,E2=np.hypot(k,m1),np.hypot(k,m2); D11=g*g/(4*D22)
    A=np.array([[0,1,0,0],[-E1**2,0,-g,0],[0,0,-gam,1],[0,0,-E2**2,-gam]],float)
    D=np.diag([0,D11,gam/E2,gam*E2+D22]); return E1,E2,A,D
def n1rate(k,gam,D22):
    """late-time growth rate of <n_1(k)> from the joint vacuum, from exact propagation"""
    E1,E2,A,D=model(k,gam,D22)
    # Van Loan: S(t)=F S0 F^T + int F D F^T
    def S(t):
        M=np.block([[-A,D],[np.zeros((4,4)),A.T]])*0.02; X=expm(M); F=X[4:,4:].T; Q=F@X[:4,4:]
        Sg=np.diag([1/(2*E1),E1/2,1/(2*E2),E2/2]); n=int(round(t/0.02)); 
        # doubling
        Ft,Qt=np.eye(4),np.zeros((4,4)); Fp,Qp=F,Q
        while n:
            if n&1: Qt=Fp@Qt@Fp.T+Qp; Ft=Fp@Ft
            Qp=Fp@Qp@Fp.T+Qp; Fp=Fp@Fp; n>>=1
        return Ft@Sg@Ft.T+Qt
    n=lambda s:(s[1,1]/E1+E1*s[0,0]-1)/2
    T=400/gam if gam else 400; return (n(S(2*T))-n(S(T)))/T
def formula(k,gam,D22):
    """rate = [D11 + g^2 S_22(omega=E1)]/(2E1), S_22 the symmetrised steady spectrum of phi_2"""
    E1,E2,A,D=model(k,gam,D22); a=A[2:,2:]; d=D[2:,2:]
    G=np.linalg.inv(-1j*E1*np.eye(2)-a); S=(G@d@G.conj().T)[0,0].real
    return (D[1,1]+g*g*S)/(2*E1)
print("CP and PPT checks: min eigenvalue of D + i(A O + O A^T)/2, O=Omega (CP) or species-1-transposed (PPT)")
for k in (0,1,10,100):
    gam=.5; E1,E2,A,D=model(k,gam,gam*np.hypot(k,m2))
    print(k,[round(np.linalg.eigvalsh(D+.5j*(A@O+O@A.T))[0]/np.linalg.norm(D),12) for O in (Om,-Om,Omt,-Omt)])
print("control: halve D11, min eigenvalues (CP, CP*, PPT, PPT*) must go negative")
E1,E2,A,D=model(1,.5,.5*np.hypot(1,m2)); D=D.copy(); D[1,1]/=2
print([round(np.linalg.eigvalsh(D+.5j*(A@O+O@A.T))[0]/np.linalg.norm(D),6) for O in (Om,-Om,Omt,-Omt)])
print("\nk, exact propagation, formula, k^2*rate   (gam=0.5, D22=gam*E2)")
gam=.5; D22=lambda k:gam*np.hypot(k,m2)
for k in (0,1,3,10,30): 
    f=formula(k,gam,D22(k)); print(k,f"{n1rate(k,gam,D22(k)):.6e} {f:.6e} {k*k*f:.5f}")
def tot(f,c): return sum(quad(f,x,y,limit=200)[0] for x,y in zip([0,1,10,100,1000],[1,10,100,1000,1e4]) if y<=c)/np.pi
print("\ncut-off   total rate, damped species 2    |  undamped species 2, best possible D22(k)")
def undamped(k):
    E1=np.hypot(k,m1); G=1/abs(m2**2-m1**2); return g*g*G/(2*E1)   # min over D22 of g^2/4D22+g^2 G^2 D22 = g^2 G
for c in (10,100,1000,1e4): print(f"{c:8.0f}  {tot(lambda k:formula(k,gam,D22(k)),c):.6f}   {tot(undamped,c):.6f}")
print("\nend-to-end response |G_2| on species 1's shell (should be constant if Lorentz invariant):")
for k in (0,10,100,1000): 
    E1=np.hypot(k,m1); print(k,abs(1/(k*k+m2**2-(E1+1j*gam)**2)), 1/abs(m2**2-m1**2))
