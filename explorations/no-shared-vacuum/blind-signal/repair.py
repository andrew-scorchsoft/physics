"""Part (e). Thin interval of mean size n with profile m(w)=a^4 along the ray.
Chains: N_k = (pi/4)^k s^4k rho^k int w1 (w2-w1)...(1-wk) prod m(wi). r = 20 N_2/N_1^2 (=1 when flat).
Generating function: psi''=lam m psi, psi(0)=0, psi'(0)=1, psi(1)=sum lam^k int(...). WKB: psi(1) -> exp(sqrt(lam) T)/(2 sqrt(lam) a_x a_y)."""
import sys,numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0,__file__.rsplit('/',1)[0]); import ratio as Q
x,w=np.polynomial.legendre.leggauss(200);x=(x+1)/2;w=w/2
def R(a): return a(0.)*a(1.)/np.sqrt(6*np.sum(w*x*(1-x)*a(x)**4))
def r(a):
    n1=6*np.sum(w*x*(1-x)*a(x)**4)
    n2=120*sum(wb*(1-b)*a(b)**4*b**3*np.sum(w*x*(1-x)*a(b*x)**4) for b,wb in zip(x,w))
    return n2/n1**2
def wkb(a,lam):   # solve for log-derivative-free scaled psi: psi=exp(g), g' = u, u'=lam m-u^2 ; start from small w
    T=np.sum(w*a(x)**2); w0=1e-9
    f=lambda t,y:[y[1],lam*a(t)**4-y[1]**2]
    s=solve_ivp(f,[w0,1],[np.log(w0),1/w0],method='LSODA',rtol=1e-11,atol=1e-11)
    lnpsi=s.y[0,-1]; return np.exp(np.sqrt(lam)*T-lnpsi)/(2*np.sqrt(lam))      # estimate of a_x a_y
def chain_linear(a):   # 2 a_x a_y g(0): ratio for ANY fixed linear rule sum c_k C_k ; wave eq phi_ll-phi_tt=V phi, V=a_ll/a
    # g(0)=(1/pi) int_0^inf psi(1;-s^2) ds ; damp with a Gaussian window -> evaluate by spectral sum
    N=900; h=1/N; g=(np.arange(1,N))*h; m=a(g)**4
    # finite-element-free: psi(1;lam) = prod(1-lam.../E_j) ; integrate numerically
    T=np.sum(w*a(x)**2); S=np.linspace(0,120/T,6001); eps=(T/30)  # Gaussian damping exp(-(eps s)^2/2) smooths g over width eps
    y=np.zeros_like(S); v=np.ones_like(S); Nn=6000; dt=1/Nn
    for k in range(Nn):
        v=v-0.5*dt*S**2*a(k*dt)**4*y; y=y+dt*v; v=v-0.5*dt*S**2*a((k+1)*dt)**4*y
    F=y*np.exp(-(eps*S)**2/2); I=(S[1]-S[0])*(F.sum()-.5*F[0]-.5*F[-1])
    return 2*a(0.)*a(1.)*I/np.pi
if __name__=="__main__":
    prof={"flat":lambda t:1+0*t,"dS 1/(1+2t)":lambda t:1/(1+2*t),"matter (1-t/2)^2":lambda t:(1-t/2)**2,"radiation 1-0.8t":lambda t:1-.8*t,"NEC-violating 1/(1+t-.2t^2)":lambda t:1/(1+t-.2*t*t)}
    for z in(0.1,0.5,1,2,5,1100):
        D,a=Q.a_of_eta(z,Q.Or); prof[f"LCDM z={z}"]=(lambda a,D:lambda t:a(np.asarray(t)*D))(a,D)
    print("profile | R link | ordering r | R*r^(-21/4) | a_x a_y/exact from chain counts (WKB lam T^2=1e4,1e6) | linear chain rule")
    for k,a in prof.items():
        T=np.sum(w*a(x)**2); e=a(0.)*a(1.); q=[] 
        if '1100' not in k: q=[round(float(wkb(a,L/T**2)/e),5) for L in(1e4,1e6)]
        cl=chain_linear(a) if '1100' not in k else np.nan
        print(f"{k:28} {R(a):.5f} {r(a):.5f} {R(a)*r(a)**-5.25:.5f} {q} {cl:.4f}",flush=True)
    # Monte Carlo of r in a thin interval (boosted diamond), z=2 and flat
    rng=np.random.default_rng(1)
    def mc(a,n,rep):
        o=[]
        amax=max(a(np.linspace(0,1,2001)))**4
        for _ in range(rep):
            M=rng.poisson(n*40); al,be=rng.random(M),rng.random(M); t=rng.random(M)*.25
            ok=(t<np.minimum(al*be,(1-al)*(1-be)))&(rng.random(M)<a(be)**4/amax)
            al,be,t=(q[ok][:] for q in(al,be,t)); ph=rng.random(len(t))*2*np.pi; X=np.sqrt(t)*np.cos(ph);Y=np.sqrt(t)*np.sin(ph)
            dA=al[:,None]-al;dB=be[:,None]-be
            C2=np.sum((dA>0)&(dB>0)&(dA*dB>(X[:,None]-X)**2+(Y[:,None]-Y)**2)); N=len(t); o.append((20*C2/(N*(N-1)),N))
        o=np.array(o); return o[:,0].mean(),o[:,0].std(ddof=1)/np.sqrt(rep),o[:,0].std(ddof=1),o[:,1].mean()
    for k in("flat","LCDM z=1","LCDM z=2"): print("MC r",k,"mean %.5f +- %.5f, single-interval scatter %.4f, mean n %.0f"%mc(prof[k],300 if k=="flat" else 600,150),"theory %.5f"%r(prof[k]),flush=True)
