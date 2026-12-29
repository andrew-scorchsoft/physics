"""Claim 1: two attacks (irregular closure; incomplete flows) and one honest non-abelian check."""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
def pb(f,g,Q,P): return sp.expand(sum(sp.diff(f,q)*sp.diff(g,p)-sp.diff(f,p)*sp.diff(g,q) for q,p in zip(Q,P)))
def flow(C,Q,P,z,t):
    X=sp.lambdify(Q+P,[sp.diff(C,p) for p in P]+[-sp.diff(C,q) for q in Q])
    return solve_ivp(lambda _,y:np.array(X(*y),float),(0,t),z,rtol=1e-11,atol=1e-12).y[:,-1]
a,u,m,b,pa,pu,pm,p=sp.symbols('a u m b pa pu pm pb'); Q=[a,u,m,b];P=[pa,pu,pm,p]
print("ATTACK 1: brackets vanish on Sigma but do not close with smooth structure functions")
Ca=pu+a*pm; Cb=p*(m**2+p**2)
br=sp.factor(pb(Ca,Cb,Q,P)); print(" {Ca,Cb} =",br,"; on Sigma (pb=0):",br.subs(p,0))
print(" flow of Cb fixes pb; {Ca,pb} =",pb(Ca,p,Q,P)," -> Sigma={pb=0, pu+a pm=0} smooth and invariant")
for A in (0.,1.):
    z=np.zeros(8); z[0]=A
    z=flow(Ca,Q,P,z,1.); z=flow(Cb,Q,P,z,1.)
    print(f" record a={A}: after flows of Ca, Cb, b={z[3]:.6f}, constraints",z[5]+z[0]*z[6],z[7])
print("ATTACK 2: polynomial, abelian, independent, incomplete flows; an inequality carries a signal")
w,pw=sp.symbols('w pw');Q=[a,u,w,b];P=[pa,pu,pw,p]
Ca=pu+a*(1+w**2)*pw; Cb=p+(1+w**2)*pw
print(" {Ca,Cb} =",pb(Ca,Cb,Q,P)," gradients independent: Ca has dpu, Cb has dpb")
for A in (0.,1.):
    z=np.zeros(8); z[0]=A; best=0
    for k in range(40):              # alternate: undo w with Ca, then advance b by 1
        if A: z=flow(Ca,Q,P,z,-np.arctan(z[2])/A)
        room=np.pi/2-np.arctan(z[2]); z=flow(Cb,Q,P,z,min(1.,0.99*room)); best=z[3]
    print(f" a={A}: clock b reached {best:.4f}  (pi/2={np.pi/2:.4f})")
print("CHECK 3: structure functions, analytic, regular: C = M(q) K, K_x=p_x+q_x q_{x+1}-type commuting energies")
# sites 0..5: clock T_x, spin-like record (q,k). energies h_x = g(k_x,k_{x+1}) commute. mix neighbours with invertible M
rng=np.random.default_rng(1); n=6
def H(k,x): return np.sin(k[x]*k[(x+1)%n])+0.3*k[x]**2 if x<n-1 else 0.3*k[x]**2
def dq(z,x):   # K_x flow : T_x'=1, q'=dh/dk
    T,q,k=z[:n],z[n:2*n],z[2*n:]; d=np.zeros(3*n); d[x]=1; d[n+x]+=0.6*k[x]
    if x<n-1: c=np.cos(k[x]*k[x+1]); d[n+x]+=c*k[x+1]; d[n+x+1]+=c*k[x]
    return d
def XC(z,x):   # on Sigma: X_C = K_x + eps(q) K_{x+1}
    return dq(z,x)+(0.8*np.sin(z[n+x]+z[(x+1)%n])*dq(z,x+1) if x<n-1 else 0)
def run(z,seq):
    for x,t in seq: z=solve_ivp(lambda _,y:XC(y,x),(0,t),z,rtol=1e-10,atol=1e-11).y[:,-1]
    return z
z0=np.r_[np.zeros(n),rng.normal(size=2*n)]; z1=z0.copy(); z1[n+5]+=1.; z1[2*n+5]-=.7; z1[n+4]+=.4; z1[2*n+4]+=.9
def pred(z,T):  # relation at site 1: q_1 - q_1(0) - T0 d h0/dk1 - T1 d h1/dk1
    k=z[2*n:]; return z[n+1]+T[0]*np.cos(k[0]*k[1])*k[0]+T[1]*(0.6*k[1]+np.cos(k[1]*k[2])*k[2])
worst=0
for z in (z0,z1):
    for _ in range(12):
        y=run(z,[(rng.integers(n),rng.normal()) for _ in range(15)]); worst=max(worst,abs(y[n+1]-pred(z0,y[:n])))
print(" records changed at sites 4,5; worst breach of site-1 relation (using clocks 0,1) over 24 orbit points:",worst)
