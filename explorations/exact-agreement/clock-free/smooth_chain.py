"""Method A (classical). Smooth, strictly local, exactly closed chain with signals.
Clock T_x per bond, K_x = p_x + g_x(T_x) h_x,  h_x = q_x P_{x+1} - q_{x+1} P_x (a rotation of (q_x,q_{x+1})).
Even bonds are active for T in (0,w)+P Z, odd ones for T in (delta+w,delta+2w)+P Z, P=2delta+2w.
Allowed clocks: |T_x-T_{x+1}|<delta.  Flows are integrated by RK4 with NO use of the exact answer."""
import numpy as np
rng=np.random.default_rng(1)
def bump(u):
    u=np.asarray(u,float); out=np.zeros_like(u); m=(u>1e-9)&(u<1-1e-9)
    out[m]=np.exp(4-1/(u[m]*(1-u[m]))); return out
uu=(np.arange(200000)+.5)/200000; NORM=bump(uu).mean()
def make(delta,w):
    P=2*delta+2*w
    def g(x,T):
        u=(T-(0 if x%2==0 else delta+w))%P
        return (np.pi/2)*float(bump(u/w))/(NORM*w)
    return P,g
def move(state,T,x,dT,g,step=.004):
    """flow of K_x by dT, RK4 on (q,P)_{x,x+1}"""
    n=max(1,int(np.ceil(abs(dT)/step))); h=dT/n
    f=lambda t,v: g(x,t)*np.array([-v[1],v[0]])   # d(q_x,q_x+1)= {q,h}
    for _ in range(n):
        v=state[[x,x+1]]; t=T[x]
        k1=f(t,v);k2=f(t+h/2,v+h/2*k1);k3=f(t+h/2,v+h/2*k2);k4=f(t+h,v+h*k3)
        state[[x,x+1]]=v+h/6*(k1+2*k2+2*k3+k4); T[x]+=h
def random_path(q,tf,delta,g,admissible=True,seed=0):
    r=np.random.default_rng(seed); nb=len(q)-1; T=np.zeros(nb); q=q.copy()
    while np.any(T<tf-1e-12):
        x=r.integers(nb); 
        if T[x]>=tf-1e-12: continue
        top=tf
        if admissible:
            for y in (x-1,x+1):
                if 0<=y<nb: top=min(top,T[y]+.999*delta)
        d=(top-T[x])*(r.random()*.9+.1) if top-T[x]>1e-3 else top-T[x]
        if d>0: move(q,T,x,d,g)
    return q
if __name__=="__main__":
    delta,w=1.,.25; P,g=make(delta,w); n=12
    # closure: g_x(T) g_{x+1}(T') must vanish whenever |T-T'|<delta
    a=np.linspace(0,P,801); G0=np.array([g(0,t) for t in a]); G1=np.array([g(1,t) for t in a])
    D=np.abs(a[:,None]-a[None]); D=np.minimum(D,P-D)
    prod=G0[:,None]*G1[None]
    print("closure: max|g g'| for |dT|<delta:",prod[D<delta].max()," and allowed to any tilt:",prod.max())
    q0=rng.normal(size=n); tf=3*P
    A=[random_path(q0,tf,delta,g,True,s) for s in range(4)]
    print("path spread, admissible clock paths  :",max(np.abs(a-A[0]).max() for a in A))
    B=[random_path(q0,tf,delta,g,False,s) for s in range(4)]
    print("path spread, tilt rule ignored (control):",max(np.abs(a-B[0]).max() for a in B))
    q1=q0.copy(); q1[2]+=1.
    C=random_path(q1,tf,delta,g,True,9)
    print("response at each site after 3 periods to a unit change at site 2:",np.round(C-A[0],6))
    print("speed (sites per clock unit)=",(np.argmax(abs(C-A[0]))-2)/tf,"  bound 1/delta =",1/delta)
    for w2 in (.25,.1,.05,.01):
        P2=2*delta+2*w2; print(f"  pulse width {w2}: speed*delta = {2*delta/P2:.4f}")
