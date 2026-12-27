"""Independent numerical checks for REPORT.md (hbar=c=1, signature -+++)."""
import numpy as np
rng=np.random.default_rng(1)
eta=np.diag([-1.,1,1,1])
# --- 1. CP threshold: kernel at fixed classical outcome f must be a positive matrix in (T+,T-)
def mineig(chi,N,K,f=0.7):
    t=np.linspace(-1.,1.,9); a,b=np.meshgrid(t,t,indexing='ij')
    M=np.exp(-(f-chi*(a+b)/2)**2/(2*N)-K*(a-b)**2/2)*np.exp(1j*f*(a-b))
    return np.linalg.eigvalsh(M).min()
print('1. single-step CP test, chi=1.3,N=0.4; threshold K=chi^2/4N')
for r in (.8,.95,1.0,1.05,1.2): print('   K/K_thr=%.2f  min eig=% .2e'%(r,mineig(1.3,.4,r*1.3**2/(4*.4))))
# --- 1b random complex chi matrices, random feasible (N,K): v'(N+K)v>=|v'chi v|; also polar optimum
worst=9;opt=[]
for _ in range(3000):
    n=4;c=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    A=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n));N=A@A.conj().T+1e-3*np.eye(n)
    K=c.conj().T@np.linalg.solve(N,c)/4
    v=rng.normal(size=n)+1j*rng.normal(size=n)
    worst=min(worst,(v.conj()@(N+K)@v).real/abs(v.conj()@c@v))
print('1b. min of v(N+K)v/|v chi v| over random matrices = %.4f (must be >=1)'%worst)
c=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4));c=c+c.T  # symmetric response; polar choice N=|chi'|/2
U,sv,V=np.linalg.svd(c);N=U@np.diag(sv)@U.conj().T/2;K=c.conj().T@np.linalg.solve(N,c)/4
print('1b. polar choice: tr(N+K)=%.6f, sum of singular values=%.6f (bound attained)'%(np.trace(N+K).real,sv.sum()))
# --- 2. Maxwell two-photon matrix elements from explicit polarisations
def pol(k):
    n=k/np.linalg.norm(k);a=np.array([1.,0,0]) if abs(n[0])<.9 else np.array([0,1.,0])
    e1=np.cross(n,a);e1/=np.linalg.norm(e1);return [e1,np.cross(n,e1)]
def Fmn(k,e):   # F_{mu nu} for outgoing photon, A=e exp(-ikx): F=-i(k_m e_n-k_n e_m)
    kl=eta@np.r_[np.linalg.norm(k),k]; el=np.r_[0,e]
    return -1j*(np.outer(kl,el)-np.outer(el,kl))
def Tmat(k1,e1,k2,e2): # <k1 k2|T_{mu nu}|0>, T=F_ma F_n^a - eta/4 F^2
    F,G=Fmn(k1,e1),Fmn(k2,e2)
    X=F@eta@G.T+G@eta@F.T
    F2=2*np.einsum('ab,ac,bd,cd',F,eta,eta,G)
    return X-eta/4*F2
def sumT2(k1,k2):
    s=0;tr=0;cons=0;P=eta@(np.r_[np.linalg.norm(k1),k1]+np.r_[np.linalg.norm(k2),k2])
    for e in pol(k1):
        for g in pol(k2):
            T=Tmat(k1,e,k2,g);Tu=eta@T@eta
            s+=np.sum(T.conj()*Tu).real;tr+=abs(np.trace(eta@T));cons+=np.abs(Tu@P).max()
    return s,tr,cons
print('2. sum_pol |T|^2/m^4 (frame-independent?), trace, conservation')
for _ in range(4):
    k1,k2=rng.normal(size=3)*rng.uniform(.1,5),rng.normal(size=3)
    m2=2*(np.linalg.norm(k1)*np.linalg.norm(k2)-k1@k2); s=sumT2(k1,k2)
    print('   %.6f  %.1e %.1e'%(s[0]/m2**2,s[1],s[2]))
c0=s[0]/m2**2
# two-body phase space int d3k1/(2pi)^3 2E1 d3k2/... (2pi)^4 delta = 1/(8pi); 1/2 identical
print('   TrW/m^4 = %.6f ; 1/(8pi)=%.6f'%(c0/(8*np.pi)/2,1/(8*np.pi)))
# --- 3. Monte Carlo of full 6-d photon phase space with cutoffs, against G mu^4 L^2/(32 pi^3)
def rateMC(mu,L,n=4_000_000):
    # integrate d3k1 d3k2: use |K|=|k1+k2|<L ; sample E1,E2 uniformly, angle via x=1-cos in [0,xmax]
    Em=(np.sqrt(L*L+mu*mu)+0)      # E1+E2 <= Em
    E1=rng.uniform(0,Em,n);E2=rng.uniform(0,Em,n)
    xm=np.minimum(2,mu**2/(2*E1*E2));x=rng.uniform(0,1,n)*xm
    m2=2*E1*E2*x;K2=(E1+E2)**2-m2;ok=(K2<L*L)&(m2<mu*mu)&(K2>=0)
    # d3k1 d3k2 -> 4pi E1^2 2pi E2^2 dE1dE2dx ; /( (2pi)^6 4 E1E2 ) ; 1/2 identical; (2pi)^4 absorbed
    w=4*np.pi*2*np.pi*E1*E2/4/(2*np.pi)**6/2*xm*Em*Em
    y=np.where(ok,w*(8*np.pi/m2)*c0*m2**2,0)
    return y.mean(),y.std()/n**.5
print('3. MC rate / [G mu^4 L^2/32pi^3]; exact finite-ratio integral alongside')
from scipy.integrate import quad
for mu,L in((1,1.),(1,5.),(1,30.)):
    r,e=rateMC(mu,L);
    ex=quad(lambda k:k*k*quad(lambda s:s/np.sqrt(k*k+s),0,mu*mu)[0],0,L)[0]/(8*np.pi**3)
    d=mu**4*L**2/(32*np.pi**3);print('   L/mu=%4g  MC %.4f +- %.4f   quad %.4f'%(L/mu,r/d,e/d,ex/d))
# --- 4. Real-time vacuum-excitation probability: P=||i f_v a + b_v||^2 checked by explicit kernels
# oscillator freq w0, T=q; causal chi(t)=real kernel on a time grid; N,K built as |chi|/2 circulant (periodic time)
n=512;dt=.1;w=2*np.pi*np.fft.fftfreq(n,dt);t=np.arange(n)*dt
for name,chit in(('oscillating',np.exp(-.3*t)*np.sin(1.1*t)),('delta-like',np.exp(-4*t)),('decaying',np.exp(-.5*t))):
    chi=np.fft.fft(chit)*dt          # e^{-iwt}: conj convention
    j=10;w0=w[j];v=np.exp(1j*w0*t)   # <1|q(t)|0> ~ e^{+i w0 t}
    Tm=np.array([[chit[(a-b)%n] for b in range(n)] for a in range(n)])*dt*dt
    # Gaussian influence functional cross term T+T-: (N+K) and antisymmetric part of chi
    S=np.abs(chi);N=.5*S
    Nt=np.fft.ifft(S).real/dt; NM=np.array([[Nt[(a-b)%n] for b in range(n)] for a in range(n)])*dt*dt
    # exponent: +T+ (NM) T-  + (i/2) T+ (chi-chi^T) T- ; prob to excite = v^dag [..] v or its transpose
    C=NM+.5j*(Tm-Tm.T); p=(v.conj()@C@v).real/(n*dt); p2=(v@C@v.conj()).real/(n*dt)
    X=chi[j]; print('4. %-11s |chi|=%.4f Im=%.4f : excite/de-excite rates %.4f %.4f ; |chi|-+|Im| = %.4f %.4f'%(name,abs(X),X.imag,p,p2,abs(X)-abs(X.imag),abs(X)+abs(X.imag)))
