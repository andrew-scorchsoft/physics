"""Random layered stars against the field of linear stars.
Checks (1) z <= Z_L(a,q), (2) phase(m) >= phase_L(a,q) at the same (a,q). Also two single-star comparisons."""
import numpy as np, sys, math
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def rhs(x,u,k):
    V,Y,Z,X=u; r2=math.exp(2*x); v=r2*V;y=r2*Y;z=r2*Z; E=1/(1-2*v);w=y+z;g=(v+y)*E
    return [Z-3*V,-(Y+Z)*g,-k*(Y+Z)*g,-g*g-(4*v+2*y)*E+X*(3-g-w*E)+k*X*(g-X)]
def st(x,u):
    V,Y,Z,X=u; r2=math.exp(2*x); v=r2*V;y=r2*Y;z=r2*Z;q=math.sqrt(1-2*v);a=(1+y-v)/q;n=(v+y)/q
    return v,y,z,X,q,a,n
def phase(x,u):
    # lifted angle of K=m/n^2 : K=1 at centre, passes +inf when X=g, then from -inf upwards
    v,y,z,X,q,a,n=st(x,u); g=n/q; w=y+z
    # K = c0 - a J/(n q^2), J=Xw/(g-X); homogeneous: num/den, den=(X-g)>0 before the pole
    den=(X-g); num=(2*y+n*n-2*a*n)/(n*q)*den+a*X*w/(n*q*q)
    return math.atan2(num,den)   # den>0: (-pi/2,pi/2); den<0,num>0 : (pi/2,pi)
def ph(x,u):
    p=phase(x,u); return p if p>-1.2 else p+2*math.pi
def linear(t,s,vt=None,x0=None):
    """linear star with eps_c=1; stop when v=vt, y=0, or X=0"""
    k=1/s; x0=math.log(math.sqrt(s))-4.5 if x0 is None else x0
    u0=cen(1.,t,k,x0)
    ev=[lambda x,u:u[1],lambda x,u:u[3]]
    if vt is not None: ev.append(lambda x,u:math.exp(2*x)*u[0]-vt)
    for e in ev:e.terminal=True
    S=solve_ivp(lambda x,u:rhs(x,u,k),(x0,60),u0,method='DOP853',rtol=1e-11,atol=1e-13,events=ev)
    why=[i for i in range(len(ev)) if len(S.t_events[i])]
    return S.t[-1],S.y[:,-1],why[0]
def cen(ec,pc,k,x0):
    r2=math.exp(2*x0); g=(ec/3+pc)
    # second-order start: p=pc-(pc+ec)g r2/2 , eps=ec-k*..., v=eps_c/3 - k(..)r2/10
    d=(pc+ec)*g/2*r2
    return [ec/3-k*d/5,pc-d,ec-k*d,3/k]
def rstar(rng,s,hard):
    """eps(p) built from the surface up: p_c=1"""
    n=rng.integers(1,6); edges=np.sort(rng.random(n-1)); edges=np.concatenate([[0],edges,[1]])
    k=1/s*(1+np.where(rng.random(n)<.45,0,rng.exponential(1.0 if not hard else .3,n)*10**rng.uniform(-1.5,1,n)))
    jump=np.where(rng.random(n)<.5,0,rng.exponential(.5,n)/s); es=rng.exponential(1)*10**rng.uniform(-1.5,.7)/s
    # jump[i] at lower edge i>0 ; surface density es
    jump[0]=0
    return edges,k,jump,es
def run(star,s,npts=6,rng=None):
    edges,k,jump,es=star; n=len(k)
    ec=es+np.sum(k*np.diff(edges))+np.sum(jump)
    # units eps_c=1
    p_edges=edges/ec; pc=1/ec
    x=math.log(math.sqrt(s))-4.5
    u=np.array(cen(1.,pc,k[-1],x)); traj=[]
    # smaller start radius so that layers near the centre are resolved
    for i in range(n-1,-1,-1):
        pe=p_edges[i]
        ev=[lambda x,u:u[1]-pe,lambda x,u:u[3]]
        for e in ev:e.terminal=True
        if u[1]<=pe: return None
        S=solve_ivp(lambda x,u:rhs(x,u,k[i]),(x,60),u,method='DOP853',rtol=1e-11,atol=1e-13,events=ev,dense_output=True)
        traj.append((x,S.t[-1],S.sol)); x=S.t[-1];u=S.y[:,-1].copy()
        if len(S.t_events[1]): return traj,(x,u),'X',pc
        if i>0 and jump[i]>0:
            v,y,z,X,q,a,nn=st(x,u); g=nn/q; J=X*(y+z)/(g-X) if X!=g else None
            z2=z-jump[i]/ec*math.exp(2*x); X2=g*J/(y+z2+J)
            u[2]-=jump[i]/ec; u[3]=X2
    return traj,(x,u),'y',pc
def field(a,q,s):
    """linear star through (a,q): returns theta/s, Z, phase"""
    vt=(1-q*q)/2
    def f(th):
        x,u,w=linear(th*s,s,vt)
        if w!=2: # ended before reaching v: (y=0 -> need larger theta ; X=0 -> smaller)
            return -1. if w==0 else 1.
        return st(x,u)[5]-a
    lo,hi=1e-4,1-1e-9
    flo,fhi=f(lo),f(hi)
    if fhi<0: return ('top',)
    if flo>0: return ('low',)
    th=brentq(f,lo,hi,xtol=1e-13)
    x,u,w=linear(th*s,s,vt)
    if w!=2: 
        for d in (1e-9,-1e-9,1e-8,-1e-8):
            x,u,w=linear((th+d)*s,s,vt)
            if w==2: break
        if w!=2: return ('edge',)
    if abs(st(x,u)[5]-a)>1e-6: return ('edge',)
    return th,st(x,u)[2],ph(x,u),st(x,u)[3]
if __name__=='__main__':
    s=float(eval(sys.argv[1])); N=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3]))
    mz=9;mp=9;cnt=0;bad=[];edge={};v1=v2=0;w1=w2=(0,)
    Cs=[]
    from collections import Counter
    ec=Counter()
    # critical linear star
    def fin(th): x,u,w=linear(th*s,s); return u[3] if w==0 else -1.
    thc=brentq(lambda t:fin(t) if fin(t)!=-1 else -1e-3,.3,.98,xtol=1e-12) ; Cst=st(*linear((thc-1e-10)*s,s)[:2])[0]
    print('s',s,'theta*',thc,'C*',Cst)
    for i in range(N):
        star=rstar(rng,s,i%2); r=run(star,s)
        if r is None: continue
        traj,(xe,ue),end,pc=r
        if end=='y': Cs.append(math.exp(2*xe)*ue[0])
        x0=traj[0][0]
        for xx in np.concatenate([x0+(xe-x0)*rng.uniform(.6,1,4),[xe-1e-6]]):
            for A,B,sol in traj:
                if A<=xx<=B: u=sol(xx)
            v,y,z,X,q,a,n=st(xx,u)
            if v<1e-3*s or X<=0: continue
            F=field(a,q,s)
            if len(F)==1: ec[F[0]]+=1; continue
            th,Z,pL,XL=F; p=ph(xx,u); cnt+=1
            dz=(Z-z)/z; dp=p-pL
            if dz<mz: mz=dz
            if dp<mp: mp=dp
            if dz<-1e-6 or dp<-1e-6: bad.append((i,xx,dz,dp,th))
            for nm,tt in (('central',pc),('crit',thc*s)):
                xl,ul,wl=linear(tt,s,v)
                if wl==2:
                    dd=p-ph(xl,ul)
                    if nm=='central' and dd<v1: v1=dd;w1=(i,xx,v,dd)
                    if nm=='crit' and dd<v2: v2=dd;w2=(i,xx,v,dd)
    print('points',cnt,'min (Z-z)/z %.3e  min phase gap %.3e'%(mz,mp),'violations',len(bad),bad[:5],dict(ec),'max C of stable',max(Cs) if Cs else None, len(Cs))
    print('single star, same central ratio: worst',w1,' critical star: worst',w2)
