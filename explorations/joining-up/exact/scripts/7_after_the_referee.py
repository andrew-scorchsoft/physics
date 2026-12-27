"""Checks made after the referee's report, with our own code and other methods.
A. The leaky-boson law (the referee's counterexample to 'the steady rate is infinite in every dimension').
   They work with energies; we work in time:  n_T(k) = c^2/(4E) int_{-T}^{T} dtau e^{iE tau} K(tau) W(tau),
   K(tau) = int ds rho(s)/E_s 2cos(E_s tau),  W = int_0^{T-|tau|} e^{-g|tau|-2gu} du,  g = kap/(2E).
B. Cells of the same law, near the end of the run and deep inside it, by direct integration over time.
C. Many cells share a packet h: rare bursts let the glow grow only as the square root of the number of cells.
   (Section C multiplies sizes only. It leaves the phase out, so it missed a wrong sign. Script 8 checks the phase.)
D. Two oscillators watched through their SUM by a classical one: does it entangle them?"""
import numpy as np
from math import pi
c=.3
xs=np.linspace(0,25,3001); xs=(xs[1:]+xs[:-1])/2; rs=xs*np.exp(-xs)*(25/3000)
def nT(k,T,kap):
    E=np.hypot(k,1); g=kap/(2*E); Es=np.sqrt(k*k+xs)
    # the slow part e^{i(E-E_s)tau}: memory in tau is about E/m^2; the fast part (E+E_s) is kept through a fine near grid
    top=min(T,400*E); tau=np.concatenate([np.linspace(0,min(top,60*E),1501)]+([np.linspace(60*E,top,1501)[1:]] if top>60*E else []))
    slow=np.array([np.sum(rs/Es*np.cos((E-Es)*t)) for t in tau])
    L=T-tau; W=np.exp(-g*tau)*(L if g==0 else -np.expm1(-2*g*L)/(2*g))
    return c*c/(4*E)*2*np.trapezoid(slow*W,tau)                        # fast part drops out except at the edges (below 1%)
print("A. leaky bosons, kap = 0.5: n_T(k) at k = 1, 10 for T = 10, 100, 1000:",[[round(float(nT(k,T,.5)),4) for T in (10,100,1000)] for k in (1,10)])
for T in (30,300,3000):
    ks=np.geomspace(.01,100*T,60); 
    f=lambda kap: np.trapezoid(np.array([nT(k,T,kap)*k for k in ks]),np.log(ks))/pi/T
    print(f"   T={T:5d}: N/T with the leak {f(.5):.4f},  without {f(0):.4f}")
def cell(gam,T,back,kap,p0=.5,nt=2500):
    v=np.sqrt(1-1/gam**2); q=np.linspace(-.4,1.4,91);dq=q[1]-q[0];Eq=np.hypot(q,1);h=np.exp(-(q-p0)**2/.08);h/=np.sqrt(np.sum(h*h*dq/(4*pi*Eq)))
    k=gam*(q+v*Eq);E=gam*(Eq+v*q); s=np.arange(.02,6,.04); P=np.linspace(-1.5,2.5,401); r_=lambda s:s*np.exp(-s)
    f=lambda s,p:np.exp(-(s-1)**2/.18-(p-p0)**2/.08); S,PP=np.meshgrid(s,P,indexing='ij'); nor=np.sum(r_(S)*f(S,PP)**2/(4*pi*np.sqrt(PP**2+S)))*.04*.01
    Es=np.sqrt(k[:,None]**2+s); amp=(dq/(4*pi*Eq)*h)[:,None]*r_(s)*f(s,gam*(k[:,None]-v*Es))/(2*Es)*.04
    lo=max(0,T-back-60*gam); t=np.linspace(lo,T,nt); A=np.array([np.sum(amp*np.exp(1j*(E[:,None]-Es)*(x-(T-back))-(kap*(T-x)/(2*E))[:,None])) for x in t])
    return abs(c*np.trapezoid(A,t))/np.sqrt(nor)
print("B. cell centred 6 gamma before the end, T = 100 gamma:",[round(float(cell(g,100*g,6*g,.5)),4) for g in (1.0001,3,30,300)],
      "  60 gamma before the end:",[round(float(cell(g,100*g,60*g,.5)),4) for g in (3,30)])
print("\nC. M packets h_i and M packets g_j. Each pair (i,j) meets once, in cell psi_ij. Kicks |0><v_ij| x squeeze(i,j; u),")
print("   v_ij = sqrt(q) O + e^{iu} sqrt(p) psi_ij, p = M q, burst size n. Exact: r = sqrt(pq n(n+1)), n_h = n_g = M q n, heat of psi_ij in each = p n.")
r=.3
print("     M     burst n     chance of any kick   n_h      n_h/(r sqrt(M))   excess heat   n_h(1+n_h) >= M r^2")
for M in (4,16,64,256,1024):
    q=.5/M**2; n=np.sqrt(.25+r*r/(M*q*q))-.5; nh=M*q*n; print(f"  {M:5d}  {n:10.3g}   {M*M*q:8.2f}           {nh:8.4f}    {nh/(r*np.sqrt(M)):.4f}           {M*q*n-nh:.1e}       {nh*(1+nh)>=M*r*r}")
print("\n   Direct check for M = 2, small burst, by building the output in Fock space (4 modes, cut-off 9):")
def direct(M=2,q=.05,n=.25,cut=9):
    # pair (i,j) burst: two-mode squeezed state on h_i,g_j. All expectation values needed reduce to that pair.
    lam=np.sqrt(n/(n+1)); a=lam**np.arange(cut)/np.sqrt(n+1); nn=np.sum(np.arange(cut)*a**2); C=np.sum(np.arange(1,cut)*a[1:]*a[:-1])
    p=M*q; vac_h=sum(q*nn for j in range(M)); resp=np.sqrt(p*q)*C; heat=p*nn; return vac_h,resp,heat-vac_h
print("   n_h, r, excess =",[round(float(x),5) for x in direct()],"; formulas:",[round(x,5) for x in (2*.05*.25,np.sqrt(.1*.05*.25*1.25),0.)])
print("\nD. rk4 on covariances (vacuum = 1/2). The field gets -lam*(record of q1+q2). Least disturbance G = lam^2/(4 sig).")
def watch(shared,lam=1.,sig=.5,Om=1.,t=1.5,N=4000):
    A=np.zeros((6,6));A[0,1]=A[2,3]=A[4,5]=1;A[1,0]=A[3,2]=-1;A[1,4]=A[3,4]=-lam;A[5,4]=-Om**2;A[5,0]=A[5,2]=-lam
    G=lam**2/(4*sig)*np.ones((2,2)) if shared else lam**2/(2*sig)*np.eye(2); D=np.zeros((6,6));D[np.ix_([1,3],[1,3])]=G;D[5,5]=sig
    V=np.diag([.5,.5,.5,.5,0,0]);f=lambda V:A@V+V@A.T+D;h=t/N
    for _ in range(N): k1=f(V);k2=f(V+h/2*k1);k3=f(V+h/2*k2);k4=f(V+h*k3);V=V+h/6*(k1+2*k2+2*k3+k4)
    V=V[:4,:4];P=np.diag([1,1,1,-1.]);J=np.kron(np.eye(2),[[0,1],[-1,0]]);sy=lambda V:np.min(abs(np.linalg.eigvals(1j*J@V))); return sy(V),sy(P@V@P)
for s in (True,False): print("   ","shared loss of coherence  " if s else "each species on its own   ","least symplectic value (legal if >= 0.5): %.4f;  after partial transpose (entangled if < 0.5): %.4f"%watch(s))
