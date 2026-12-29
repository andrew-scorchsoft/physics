"""Can the ORDER of a 4D Poisson web tell where a point mass is? The coefficient, by exact first-order integrals.
Weak static field of a mass, Phi=-GM/r. Volume density 1+2e/r. Light from a to b takes D+2e L, L=ln((ra+rb+D)/(ra+rb-D)). e=GM/R.
Interval between (-1,0) and (1,0), R=1. f = fraction of pairs of points that are related (order only: no labels, no scale).
E f = 2A/V^2 at any web density (Mecke). Times are done by hand: for places a,b the area of {tb-ta>D} is (S-D)^2/2,
S=Ta+Tb, T=1-r-2e L0. Then only an integral over places is left. b = distance of the mass from the central line.
Claim to test: c=0 if b>1 (Phi is harmonic inside, so its average over spheres is Phi(0), and a constant Phi is only a change of units)."""
import numpy as np
rng=np.random.default_rng(7)
lag=lambda p,q,D: np.log((p+q+D)/np.maximum(p+q-D,1e-300))
def ball(n):
    x=rng.normal(size=(n,3)); r=rng.uniform(0,1,n)**(1/3); return x/np.linalg.norm(x,axis=1)[:,None]*r[:,None],r
B=4*np.pi/3; V=2*np.pi/3
def coef(b,batches=40,n=1_000_000):
    m=np.array([b,0,0.]); o=[]
    for _ in range(batches):
        a,ra=ball(n); q,rb=ball(n); D=np.linalg.norm(a-q,axis=1); ma=np.linalg.norm(a-m,axis=1); mb=np.linalg.norm(q-m,axis=1)
        s=2-ra-rb-D; k=s>0; La,Lb,Lab=lag(ma,b,ra),lag(mb,b,rb),lag(ma,mb,D)
        g=.5*s*s*k; dA=2*(1/ma+1/mb)*g-2*s*k*(La+Lb+Lab)
        v=2*(1-ra); dv=4*(1-ra)/ma-4*La
        A=B*B*g.mean(); W=B*v.mean(); o.append([2*A/W**2, 2*B*B*dA.mean()/V**2-2*0.1*B*dv.mean()/V, W])
    o=np.array(o); return o.mean(0),o.std(0,ddof=1)/np.sqrt(batches)
if __name__=="__main__":
    n=10_000_000; t=rng.uniform(-1,1,n); r=rng.uniform(0,1,n)**(1/3); k=np.abs(t)+r<1; t,r=t[k],r[k]
    h=(((1+t)**2-r*r)**2+((1-t)**2-r*r)**2)/16; z=h.var(); print(f"spread: var f = 4 zeta/N, zeta={z:.6f}; mean f {h.mean():.5f}")
    G,c0,hb,u=6.674e-11,2.998e8,1.0546e-34,1.6605e-27; lP=np.sqrt(hb*G/c0**3); eps=G*86.9*u/c0**2
    for b in (.05,.1,.2,.3,.5,.7,.9,1.1,1.5,3.):
        (f,c,W),(_,dc,_)=coef(b); q=(2*np.pi/3)*c*c/(64*z)
        R=.54/(1+b); T=c0*1.04
        s1=abs(c)*eps/R*np.sqrt((2*np.pi/3)*(R/lP)**4)/(2*np.sqrt(z)); X=q*eps**2*R*T/lP**4
        print(f"b={b}: f={f:.5f} V={W:.5f} (2pi/3={V:.5f}) c={c:+.5f}+-{dc:.5f} | X_order = {q:.2e} rho (GM)^2 R T"
              +(f" | Rb, R={R:.2f} m: one interval gives {s1:.1e} sd, X={X:.1e}, spacing for X=1.27: {(X*lP**4/1.27)**.25:.1e} m = {(X/1.27)**.25:.1e} l_P" if b<1 else ""),flush=True)
