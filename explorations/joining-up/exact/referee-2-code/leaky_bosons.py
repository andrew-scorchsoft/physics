"""Second referee. Leaky bosons in 1 dimension, m = 1, rho(s) = s e^{-s}, c = 0.3, kappa = 0.5 (the page's numbers).
Method: closed forms in energy. No time stepping. Both frequency terms kept. Packets with compact support, as (iii) asks.
a_k(T) - (leak of a_k(0)) = c int_0^T e^{iEt - kap (T-t)/2E} J_k(t) dt."""
import numpy as np
from numpy.polynomial.legendre import leggauss
m2=1.; c=.3
rho=lambda s:s*np.exp(-s)
def comp(edges,n):
    x,w=leggauss(n); X=[];W=[]
    for a,b in zip(edges[:-1],edges[1:]): X.append((a+b)/2+(b-a)/2*x);W.append((b-a)/2*w)
    return np.concatenate(X),np.concatenate(W)
def sgrid(width):                       # cluster nodes at s = m^2, where the resonance sits
    g=np.geomspace(min(max(width/20,1e-9),.05),1,40); e=np.unique(np.concatenate([[0],1-g[::-1],[1],1+g,np.linspace(2,30,40)])); return comp(e,24)
def occ(k,T,kap):
    E=np.hypot(k,1); S,W=sgrid(E/T); Es=np.sqrt(k*k+S); g=kap/(2*E)
    tot=0
    for w in ((m2-S)/(E+Es), E+Es): tot+=np.sum(W*rho(S)/Es*abs((np.exp(-g*T)-np.exp(1j*w*T))/(1j*w+g))**2) if g>0 else np.sum(W*rho(S)/Es*(np.sin(w*T/2)*2/w)**2)
    return c*c/(4*E)*tot
def total(T,kap):
    K,W=comp(np.concatenate([[0],np.geomspace(.05,3000*T,70)]),8)
    return 2*np.sum(W*np.array([occ(k,T,kap) for k in K]))/(2*np.pi)
print("N/T:   T     leak 0.5     no leak   (all k, both signs of k)")
for T in (30,100,300,1000,3000): print(f"   {T:7d}   {total(T,.5)/T:.5f}     {total(T,0.)/T:.5f}")
def limit(kap):        # E = xT, T -> infinity: n = c^2 int rho |1-exp((i del-kap)/2x)|^2/(del^2+kap^2), del = m^2 - s
    x,w=comp(np.concatenate([[1e-6],np.geomspace(1e-3,1e5,120)]),8); S,WS=sgrid(kap/10); d=m2-S
    n=np.array([np.sum(WS*rho(S)*abs(1-np.exp((1j*d-kap)/(2*X)))**2/(d*d+kap*kap)) for X in x]); return c*c*np.sum(w*n)/np.pi
print(f"   exact limit of N/T as T grows, kap = 0.5: {limit(.5):.5f}")
S,W=sgrid(.05); print(f"   level each fast mode fills to: c^2 int rho/((s-m^2)^2+kap^2) = {c*c*np.sum(W*rho(S)/((S-1)**2+.25)):.5f}")
bump=lambda x:np.where(abs(x)<1,np.exp(-1/np.clip(1-x*x,1e-12,None)),0.)
def resp(gam,back,Tprime,kap):
    """cell at rest: h = bump on q in (0.1,0.9); psi = one T_2-quantum, bump in mass^2 (0.4,1.6) and in momentum (0,1).
    Boosted by gam, centred back*gam before the end; the run lasts Tprime*gam."""
    q,wq=comp(np.linspace(.1,.9,9),16); s,ws=comp(np.linspace(.4,1.6,25),16); v=np.sqrt(1-1/gam**2)
    Eq=np.hypot(q,1); h=bump((q-.5)/.4); h/=np.sqrt(np.sum(wq*h*h/(4*np.pi*Eq)))
    p,wp=comp(np.linspace(0,1,9),16); f=lambda s,p:bump((s-1)/.6)*bump((p-.5)/.5)
    P,SS=np.meshgrid(p,s,indexing='ij'); nor=np.sqrt(np.sum(wp[:,None]*ws*rho(SS)*f(SS,P)**2/(4*np.pi*np.sqrt(P*P+SS))))
    k=gam*(q+v*Eq); E=gam*(Eq+v*q); K,S=np.meshgrid(k,s,indexing='ij'); EE=E[:,None]; Es=np.sqrt(K*K+S)
    w=(m2-S)/(EE+Es); g=kap/(2*EE);                                # its momentum in the cell's frame, by light-cone parts (stable at large boost)
    pl=K+Es; pr=(pl/(gam*(1+v))-S/pl*(gam*(1+v)))/2
    T=Tprime*gam; Kt=np.exp(1j*w*back*gam)*(1-np.exp(-(1j*w+g)*T))/(1j*w+g)
    return abs(c*np.sum((wq*h/(4*np.pi*Eq))[:,None]*ws*rho(S)*f(S,pr)/(2*Es)*Kt))/nor
print("\nresponse of one compact cell. Rows: distance before the end, over gamma. Run 12 gamma long and 100 gamma long.")
for back in (3,6,12,30,60):
    print(f"   {back:3d}:  T=12 gam",[round(float(resp(g,back,12,.5)),4) for g in (1.,3,30,300,3000)] if back<=12 else "-","  T=100 gam",[round(float(resp(g,back,100,.5)),4) for g in (1.,3,30,300,3000)])
print("no leak, 50 before the end of a run of 100 gamma:",[round(float(resp(g,50,100,0.)),4) for g in (1.,3,30,300,3000)])
print("no leak, distance from the end 5,10,20,40 (run of 200): shortfall from the full response",[f"{resp(1.,200,400,0.)-resp(1.,b,200,0.):.1e}" for b in (5,10,20,40)])
