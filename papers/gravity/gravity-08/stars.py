"""Independent star solver: structure plus the zero-frequency mode, for layered equations of state with 0 <= dp/deps <= s.
usage: stars.py curve | stars.py sample SEED N. Writes curve.csv or sample_SEED.csv. Double precision, not a proof."""
import sys,csv
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def rhs(x,u,k):
    v,y,z,X=u; w=y+z; E=1/(1-2*v); g=(v+y)*E
    return [z-v,2*y-w*g,2*z-k*w*g,-(g*g+(4*v+2*y)*E)+X*(3-g-w*E)+k*X*(g-X)]
def star(q,layers,tol=1e-10):
    """q = p_c/eps_c (eps_c=1). layers = [(pressure at bottom, k, density drop there), ...], last bottom 0.
    Returns C, X, J at the surface and whether the star is strictly stable."""
    r2=1e-7; k=layers[0][1]; z=4*np.pi*r2; y=q*z; v=z/3; x=0.
    y-=(y+z)*(v+y)/2; u=[v,y,z,3/k]
    for pb,k,drop in layers:
        ev=lambda x,u,k:u[1]-4*np.pi*r2*np.exp(2*x)*pb
        ev.terminal=True; ev.direction=-1
        node=lambda x,u,k:u[3]; node.terminal=True; node.direction=-1
        s=solve_ivp(rhs,(x,x+60),u,args=(k,),method='DOP853',rtol=tol,atol=1e-14,events=[ev,node],first_step=1e-4)
        if len(s.t_events[1]): return s.y[0,-1],-1.,0.,False
        if not len(s.t_events[0]): return None
        x=s.t[-1]; v,y,z,X=s.y[:,-1]; g=(v+y)/(1-2*v)
        if drop>0:
            w=y+z; J=X*w/(g-X); dz=min(drop*4*np.pi*r2*np.exp(2*x),z-1e-12); z-=dz; w=y+z
            X=g*J/(w+J)
            if X<=0: return v,X,0.,False
        u=[v,y,z,X]
    return v,X,X*z/(g-X),X>0
def linear(q,s): return star(q,[(0.,1/s,0.)])
def cstar(s):
    # p = s(eps-eps0): first zero of X at the surface as the central ratio q grows
    f=lambda q:linear(q,s)[1]
    a=.02*s
    while f(a+.02*s)>0: a+=.02*s
    b=a+.02*s
    # f jumps to -1 beyond the zero, so bisect on stability
    for _ in range(48):
        m=.5*(a+b)
        if f(m)>0: a=m
        else: b=m
    return linear(a,s)[0],a
if __name__=='__main__':
    if sys.argv[1]=='curve':
        S=[1/3]+[round(.35+.025*i,3) for i in range(27)]
        with open('curve.csv','w') as f:
            o=csv.writer(f); o.writerow(['s','C_star','q_star'])
            for s in S: c,q=cstar(s); o.writerow([s,'%.10f'%c,'%.10f'%q])
        c,qs=cstar(1/3)
        with open('linear_third.csv','w') as f:
            o=csv.writer(f); o.writerow(['q','C','J'])
            for a in list(np.linspace(.002,.995,90)*qs)+[qs]: c,X,J,ok=linear(a,1/3); o.writerow([a,c,J])
    else:
        seed,n=int(sys.argv[2]),int(sys.argv[3]); R=np.random.default_rng(seed); s=1/3; rows=[]
        while len(rows)<n:
            m=R.integers(1,6); q=s*R.uniform(.25,1.)*R.uniform(.6,1.)
            pb=np.sort(R.uniform(0,1,m))[::-1]**R.uniform(.5,2)*q; pb[-1]=0
            ks=3*np.where(R.random(m)<.5,1,1/R.uniform(.1,1,m)); eps=1.; top=q; L=[]; ok=True
            for i in range(m):
                eps-=ks[i]*(top-pb[i]); 
                if eps<=0: ok=False; break
                d=eps*R.uniform(0,.5)*(R.random()<.4)*(i<m-1); eps-=d; L.append((pb[i],ks[i],d)); top=pb[i]
            if not ok: continue
            r=star(q,L,1e-9)
            if r is None: continue
            rows.append((q,m,r[0],r[2],int(r[3])))
        with open(f'sample_{seed}.csv','w') as f: o=csv.writer(f); o.writerow(['q','layers','C','J','stable']); o.writerows(rows)
