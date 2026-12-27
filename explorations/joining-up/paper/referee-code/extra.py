"""Referee, unrefereed. 1: least mean delay for a kernel h(t)>=0. 2: Prop 4 with wide windows of boost. 3: eq (rate) on the paper's own example, d=1."""
import numpy as np, cvxpy as cp, sky_bounds as sb
hbc=sb.hbc;hb=sb.hb
def pos(L=40e-6,K=6e5,nw=120,nt=200,ne=30,nd=24):
    """LP: |g| replaced by the largest of nd directions, so f is at most 1% low"""
    from scipy.optimize import linprog
    wed=np.geomspace(K*1e-2,K*30,nw+1);E0=np.geomspace(K*1e-2,K*20,ne);A=sb.amat(E0,wed,(hbc/L)**2);w=np.sqrt(wed[1:]*wed[:-1])
    te=np.concatenate([[0],np.geomspace(3e-2,60,nt)])/K;t=(te[1:]+te[:-1])/2;W=w[:,None]*np.diff(te)   # triangles-free: flat boxes in time, integrated exactly
    si=np.sinc(W/2/np.pi);C=np.cos(np.outer(w,t))*si;S=np.sin(np.outer(w,t))*si;rows=[];b=[]
    for a in 2*np.pi*np.arange(nd)/nd: rows.append(np.hstack([np.cos(a)*C+(np.sin(a)+1)*S,-np.eye(nw)]));b.append(np.zeros(nw))
    for r in A:
        if r.max()>1e-6: rows.append(np.hstack([np.zeros(len(t)),r/r.max()])[None]);b.append([1/r.max()])
    q=linprog(np.concatenate([t*K,np.zeros(nw)]),A_ub=np.vstack(rows),b_ub=np.concatenate(b),A_eq=np.concatenate([np.ones(len(t)),np.zeros(nw)])[None],b_eq=[1],bounds=(0,None),method="highs")
    return (q.fun/K*hb if q.fun else None),q.message[:60]
print("1. positive kernel, 40 um: least mean delay (discretised, so a rough guide)",*pos(),flush=True); print("   coarser",*pos(nw=100,nt=160,ne=30),flush=True)
def wide(gc,half,L=40e-6,Mlen=1e-3,nu=60,ng=40):
    M=hbc/Mlen;mm=hbc/L;ued=np.linspace(np.log(1e-3*M),np.log(mm),nu+1);ged=np.linspace(np.log(gc)-half,np.log(gc)+half,ng+1)
    mu=np.exp((ued[1:]+ued[:-1])/2);g=np.exp((ged[1:]+ged[:-1])/2);w=mu[:,None]*g;s=(mu**2)[:,None]*np.ones((1,ng))
    E0=np.geomspace(max(3e3,1e-3*M*gc),min(4e11,mm*gc*30),40);A=np.zeros((len(E0),nu,ng))
    for i,e in enumerate(E0):
        for z,q in zip(sb.zn,sb.zw):
            E=e*(1+z);A[i]+=2*s*w*np.diff(ued)[:,None]*np.diff(ged)*q*(1+z)**-3/sb.Hz(z)*sb.G/(4*np.pi**3)*s*(s<4*E*(w-E))*sb.conv/sb.bud(e)
    p=2/np.pi*(np.arctan(np.exp(ued[1:])/M)-np.arctan(np.exp(ued[:-1])/M));x=cp.Variable((nu,ng));t=cp.Variable()
    cons=[x>=0,x<=1]+[cp.sum_squares(cp.multiply(np.sqrt(A[i].ravel()/2),cp.vec(x,order='C')))<=1 for i in range(len(E0)) if A[i].max()>0]+[t<=2/np.pi*(np.arctan(M/mm)+np.arctan(1e-3))+p@x[:,j] for j in range(ng)]
    return sb.solve(cp.Problem(cp.Maximize(t),cons))
for gc,h in((1e12,3),(1e13,3),(1e14,3),(1e14,5),(3e15,3)): print(f"2. boosts {gc*np.exp(-h):.0e} to {gc*np.exp(h):.0e}: some boost there has g(iM gam, iM gam v) <= {wide(gc,h):.3f}",flush=True)
# 3. record J=T2+T2', (box+m^2)phi=-cJ, d=1. n(k)=c^2/(4E) int ds rho/E_s (|chi-|^2+|chi+|^2). psi=phi_psi: <0|J|psi>.
m=1.;c=1.;sm=np.linspace(4,9,4001);rho=lambda s:np.where((s>4)&(s<9),((s-4)*(9-s))**2,0)
m=2.5   # inside the spread, m^2=6.25
def n(k,T):
    E=np.hypot(k,m);Es=np.sqrt(k*k+sm);ch=lambda x:2*np.sin(x*T/2)/np.where(abs(x)<1e-12,1e-12,x);return np.trapezoid(rho(sm)/Es*(ch(E-Es)**2+ch(E+Es)**2),sm)*c*c/(4*E)
# T2 one-particle space: spectral density rho(s) theta(p0) d^2p/(2pi) ; |psi> = int d^2p A(p)|p>, w=max|A|^2 rho/(2pi) normalised by int |A|^2 rho/2pi =1
p0=np.linspace(0,14,2801);p1=np.linspace(-6,6,241);P0,P1=np.meshgrid(p0,p1,indexing='ij');s=P0**2-P1**2
A=((abs(P1-.6)<.8)&(P0>0)).astype(float)*np.exp(-(P1-.6)**2*3);D=A**2*rho(s)/(2*np.pi);N=D.sum()*(p0[1]-p0[0])*(p1[1]-p1[0]);w=(D/N).max();A/=np.sqrt(N)
for T in(20.,60.,150.):
    for k in(.6,1.):
        j=np.argmin(abs(p1-k));E=np.hypot(p1[j],m);tt=np.linspace(-T,2*T,1201);amp=A[:,j]*rho(s[:,j])/(2*np.pi)
        # a(k) response at time shift t: c * int_0^T dt' e^{iEt'} int dp0 amp e^{-ip0(t'-t)}; a_k normalised with (2pi)2E delta: factor from mode eq = c, Fourier in x gives (2pi) delta -> 1
        dx=E-p0;win=np.where(abs(dx)<1e-9,T,(np.exp(1j*dx*T)-1)/(1j*np.where(abs(dx)<1e-9,1,dx)))
        cT=c*np.array([np.sum(amp*win*np.exp(1j*p0*t))*(p0[1]-p0[0]) for t in tt])
        rhs=np.trapezoid(abs(cT)**2,tt)/(2*E*(2*np.pi)**2*w)
        print(f"3. T={T:.0f} k={p1[j]:.2f}: n_T(k)={n(p1[j],T):.4f}, right side of (rate) {rhs:.4f}, ratio {rhs/n(p1[j],T):.3f}; n E/T={n(p1[j],T)*E/T:.3f} vs pi rho(m^2)={np.pi*rho(np.array(m*m)):.3f}")
