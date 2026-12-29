"""Independent check of G23 Lemma 3: explicit GKLS generators on two truncated oscillators ('pair modes').
Kicks K_up=a c1^+ + b c2^+, K_dn=c c1 + d c2 (many of each), direct force h c1^+c2 + h.c."""
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(3)
c=np.diag(np.sqrt([1.,2.]),1); I=np.eye(3); c1=np.kron(c,I); c2=np.kron(I,c); dag=lambda x:x.conj().T
def gen(up,dn,h,rho):
    Ks=[u[0]*dag(c1)+u[1]*dag(c2) for u in up]+[v[0]*c1+v[1]*c2 for v in dn]
    H=h*dag(c1)@c2; H=H+dag(H); out=-1j*(H@rho-rho@H)
    for K in Ks: out=out+K@rho@dag(K)-.5*(dag(K)@K@rho+rho@dag(K)@K)
    return out
def PT(r): return r.reshape(3,3,3,3).transpose(0,3,2,1).reshape(9,9)
def ket(i,j): v=np.zeros(9); v[3*i+j]=1; return v
def first_order_ppt(up,dn,h):
    """min eigenvalue of first-order PT in the kernel of the zeroth-order state, for |1,0>,|0,1>"""
    m=9
    for s in (ket(1,0),ket(0,1)):
        L=PT(gen(up,dn,h,np.outer(s,s))); keep=[i for i in range(9) if s[i]==0]
        m=min(m,np.linalg.eigvalsh(L[np.ix_(keep,keep)])[0])
    return m
# identify pull: d<c2>/dt coefficient of <c1>, read off dynamics directly
def pull(up,dn,h):
    s=(ket(0,0)+ket(1,0))/np.sqrt(2); r=np.outer(s,s); return 2*abs(np.trace(c2@gen(up,dn,h,r)))
viol=0; nP=0; best=0
for t in range(6000):
    ku,kd=rng.integers(1,3,size=2)
    up=(rng.normal(size=(ku,2))+1j*rng.normal(size=(ku,2)))*10**rng.uniform(-1.5,.3,size=(1,2))
    dn=(rng.normal(size=(kd,2))+1j*rng.normal(size=(kd,2)))*10**rng.uniform(-1.5,.3,size=(1,2))
    h=(rng.normal()+1j*rng.normal())*10**rng.uniform(-3,.3)
    if first_order_ppt(up,dn,h)<-1e-12: continue
    nP+=1; u1,u2=(abs(up)**2).sum(0); d1,d2=(abs(dn)**2).sum(0); F=pull(up,dn,h); D1=(d1-u1)/2
    r1=F/(np.sqrt(u2)*(np.sqrt(d1)+np.sqrt(u1))); r2=(np.hypot(D1,F)-D1)/(u1+u2); best=max(best,r1); viol+= (r1>1+1e-9) or (r2>1+1e-9)
print("PPT-passing generators:",nP," violations of (pull) or (sharp):",viol," largest |F|/bound:",round(best,3))
# control: no noise, direct force entangles
print("control, h only: PT eigenvalue",first_order_ppt(np.zeros((1,2)),np.zeros((1,2)),.3))
# is (sharp) reached?  minimise u1+u2 at |F|=1 for given D1 with PPT penalty
for D1 in (0,.5,2):
    def cost(x):
        up=np.array([[x[0]+1j*x[1],x[2]+1j*x[3]]]); u1=abs(up[0,0])**2; d1=u1+2*D1
        dn=np.array([[np.sqrt(d1),x[4]+1j*x[5]],[0,x[6]]]); h=x[7]+1j*x[8]
        F=pull(up,dn,h); s=1/max(F,1e-9)
        return u1+abs(up[0,1])**2+200*(F-1)**2+200*max(0,-first_order_ppt(up,dn,h))
    b=min((minimize(cost,rng.normal(size=9),method="Nelder-Mead",options=dict(maxiter=9000,maxfev=9000,xatol=1e-7,fatol=1e-9)).fun for _ in range(8)))
    print("D1=%.1f  least u1+u2 found %.3f   bound %.3f"%(D1,b,np.hypot(D1,1)-D1))
