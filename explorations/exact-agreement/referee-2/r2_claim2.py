"""Claim 2: tent bound and sharpness with pulsed swap gates; closing tilt; and an exactly closed smooth global version."""
import numpy as np, sympy as sp
rng=np.random.default_rng(0)
# gate e=(x,x+1) fires when clock T_x crosses integer n with n+x even. data = N reals, gate = rotation by ang.
N=30
def advance(U,T,x,new,ang):
    for n in range(int(np.floor(T[x]))+1,int(np.floor(new))+1):
        if (n+x)%2==0 and x<N-1:
            c,s=np.cos(ang),np.sin(ang); r=U[[x,x+1]].copy(); U[x]=c*r[0]+s*r[1]; U[x+1]=-s*r[0]+c*r[1]
    T[x]=new
def path(final,delta,ang,steps=4000):
    U=np.eye(N);T=np.full(N,.5);
    while (T<final-1e-12).any():
        x=rng.integers(N); lim=min([final]+[T[y]+delta for y in (x-1,x+1) if 0<=y<N])
        if lim>T[x]: advance(U,T,x,T[x]+(lim-T[x])*rng.uniform(.3,1) if lim-T[x]>1e-3 else lim,ang)
    return U
for d in (0.5,0.9,0.999,1.05,1.3,1.8):
    A=[path(8.5,d,1.0) for _ in range(6)]
    print(f"tilt<{d}: spread of final map over random paths {max(abs(a-A[0]).max() for a in A):.2e}")
U=path(12.5,0.999,np.pi/2); x0=N//2
print("swap gates, clock advance 12: record at",x0,"depends on",np.flatnonzero(abs(U[x0])>1e-9)," => distance/advance =",abs(np.flatnonzero(abs(U[x0])>1e-9)-x0).max()/12)
U=path(12.5,0.999,1.0); dep=np.flatnonzero(abs(U[x0])>1e-9); print("generic gates: furthest",abs(dep-x0).max(),"tent bound tau/delta+2r =",12+2)
# Global smooth system: K_x = p_x + lam(1+w_x^2)pi_x - lam(1+w_{x-1}^2)pi_{x-1} + f_x(T_x) chi(c_x)chi(c_{x-1}) G_x, c_x=atan w_x - lam(T_x-T_{x+1})
T=sp.symbols('T0:4');pT=sp.symbols('p0:4');w=sp.symbols('w0:3');pi=sp.symbols('r0:3');q=sp.symbols('q0:4');k=sp.symbols('k0:4');lam=sp.symbols('lam')
Q=T+w+q;P=pT+pi+k
pb=lambda f,g: sum(sp.diff(f,a)*sp.diff(g,b)-sp.diff(f,b)*sp.diff(g,a) for a,b in zip(Q,P))
chi=sp.Function('chi'); f=[sp.Function(f'f{x}') for x in range(3)]
c=[sp.atan(w[x])-lam*(T[x]-T[x+1]) for x in range(3)]
K=[]
for x in range(4):
    h=pT[x]
    if x<3: h+=lam*(1+w[x]**2)*pi[x]+f[x](T[x])*chi(c[x])*(chi(c[x-1]) if x>0 else 1)*(q[x]*k[x+1]-q[x+1]*k[x])
    if x>0: h-=lam*(1+w[x-1]**2)*pi[x-1]
    K.append(h)
for x in range(4):
    for y in range(x+1,4):
        e=sp.simplify(pb(K[x],K[y]))
        if e!=0:
            fac=f[x](T[x])*f[y](T[y])*chi(c[x]); r=sp.simplify(e/fac)
            print(f"{{K{x},K{y}}} = f{x}(T{x}) f{y}(T{y}) chi(c{x}) * regular:",not r.has(sp.zoo), "| still has f?",r.has(sp.Function('f0')) or r.has(sp.Function('f1')))
        else: print(f"{{K{x},K{y}}} = 0 identically")
print("The product f_x f_{x+1} chi vanishes for all T,w once |c|<eps forces |T_x-T_{x+1}|<(pi/2+eps)/lam < pulse gap.")
gap=.8;eps=.1;lam_=(np.pi/2+eps)/(gap*.99)   # pulses of width .1 at integers: gap between neighbouring pulse layers .8+
bump=lambda s,W: np.where(abs(s)<W,np.exp(-1/np.maximum(1e-300,1-(s/W)**2)),0.)
t0,t1,ww=rng.uniform(0,20,10**6),0,0
t1=t0+rng.normal(0,1.5,10**6); ww=np.tan(rng.uniform(-np.pi/2,np.pi/2,10**6))
f0=sum(bump(t0-n,.1) for n in range(0,21,2)); f1=sum(bump(t1-n,.1) for n in range(1,24,2))
print("max |f0 f1 chi| over 1e6 random points:",(f0*f1*bump(np.arctan(ww)-lam_*(t0-t1),eps)).max(),"| without chi:",(f0*f1).max())
