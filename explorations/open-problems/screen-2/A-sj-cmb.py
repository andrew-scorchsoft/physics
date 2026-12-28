"""Q0008. Sorkin-Johnston state of a massless field (tensor modes / simplest stand-in for ripples) mode by mode in FLRW.
i*Delta_k = i(A B - B A); SJ = positive part in L2(a^4 d eta) => W = 1/2[ (|B|/|A|) A A + (|A|/|B|) B B + i(..)] with A,B orthogonal.
A = regular (growing) solution, A(0)=1; B = decaying one, a^2(A B' - B A')=1.
Reports the primordial power in the growing mode, its slope, and how much of the late-time variance oscillates
out of step (coherence: 1 = pure standing wave as in the microwave sky, 0 = no acoustic peaks)."""
import numpy as np
from scipy.integrate import solve_ivp
Or,Om=9.1e-5,0.31; OL=1-Or-Om
def run(k,af):           # k in units a0 H0; integrate in ln a
    H=lambda a: np.sqrt(Or/a**4+Om/a**3+OL)
    a0=min(1e-7,1e-3*np.sqrt(Or)/k); x0=np.log(a0)
    # y: phi_A, a^2 phi_A' ; phi_B, a^2 phi_B'(conf. time); integrals AA, BB, AB of a^4 deta
    def f(x,y):
        a=np.exp(x); h=1/(a*H(a))         # d eta/d ln a
        A,pa,B,pb,*_=y; w=a**4*h
        return [h*pa/a**2,-h*k*k*a*a*A,h*pb/a**2,-h*k*k*a*a*B,w*A*A,w*B*B,w*A*B]
    eta0=a0/np.sqrt(Or); y0=[1,-k*k*Or*eta0**3/3,-1/(Or*eta0),1.,0,0,0]
    s=solve_ivp(f,(x0,np.log(af)),y0,method='DOP853',rtol=1e-9,atol=1e-30)
    AA,BB,AB=s.y[4:,-1]; c=AB/AA; BB=BB-c*c*AA; r=np.sqrt(BB/AA)
    GG=.5*(r+c*c/r); G2=.5/r; X=-.5*c/r       # W = GG AA + G2 BB + X(AB+BA)
    sA=np.sqrt(Or)/k; sB=1/np.sqrt(Or)        # radiation era: a*A = sA sin(k eta), a*B = -sB cos(k eta)
    M=np.array([[GG*sA*sA,X*sA*sB],[X*sA*sB,G2*sB*sB]]); e=np.linalg.eigvalsh(M)
    return k**3/(2*np.pi**2)*GG, (e[1]-e[0])/(e[1]+e[0])
if __name__=="__main__":
    ks=np.array([3,10,30,100,300,1000.])
    for af in (1/1100.,1.,np.e**2,1e4):
        r=[run(k,af) for k in ks]; P=np.array([z[0] for z in r]); 
        print("region ends at a=%.3g"%af," slope dlnP/dlnk:",np.round(np.diff(np.log(P))/np.diff(np.log(ks)),2)," coherence:",np.round([z[1] for z in r],3)," P/H0^2:",["%.2g"%p for p in P],flush=True)
    print("seen: slope n_s-1 = -0.035, coherence 1, P = 2.1e-9;  (H0/M_Planck,reduced)^2 = %.1e"%((1.44e-42/2.435e18)**2))
