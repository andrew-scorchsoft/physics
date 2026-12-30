"""Referee's own test of EXTEND.md, Lemma 2 (energy identity) and Theorem 2.  Shares no code with the author's scripts.
Charges are (2+m) x 2 arrays in a basis where the form is diag(+,+,-,...,-).  Gradients are analytic.
Quadrature: Becke partition of unity, spherical grids about each centre (any number of centres, no symmetry used), and
for two centres also bipolar coordinates with a Duffy map at each centre, which converge exponentially.
  python referee_extend.py identity 0|1|2 (two centres | three | 5D asymptotics) ; refine SEED (one hard three-centre case, best of 60 planes Q) ; author ; search SEED ; scan SEED"""
import numpy as np,sys
def eta(m): return np.r_[1.,1.,-np.ones(m)]
def T(G,K): return G.T@(eta(len(G)-2)[:,None]*K)
def sy(G,K): t=T(G,K); return 2*(t[0,1]-t[1,0])
def rab(X): return np.linalg.norm(X[:,None]-X[None],axis=2)
def bigM(Gs,h,X):
    n=len(Gs); r=rab(X); M=np.zeros((2*n,2*n))
    for a in range(n):
        for b in range(n):
            if a!=b: M[2*a:2*a+2,2*b:2*b+2]=-2*T(Gs[a],Gs[b])/r[a,b]; M[2*a:2*a+2,2*a:2*a+2]+=2*T(Gs[a],Gs[b])/r[a,b]
        M[2*a:2*a+2,2*a:2*a+2]+=2*T(Gs[a],h)
    assert abs(M-M.T).max()<1e-7*abs(M).max(),"Denef equations fail"
    return (M+M.T)/2
def om(Gs,X,p,d,r):
    w=np.zeros_like(p); R=rab(X)
    for a in range(len(Gs)):
        for b in range(a): w+=sy(Gs[b],Gs[a])*np.cross(d[:,b],d[:,a])/(r[:,a]*r[:,b]*R[a,b]*(r[:,a]+r[:,b]+R[a,b]))[:,None]
    return w
def dens(Gs,h,X,z,p,flip=1,Q=None):
    """rows: S-term, omega-term (with its minus sign), chi-term, grad f . B for f=sum 1/r_a; and det H_+ (scaled)"""
    G=np.array(Gs); d=p[:,None]-X[None]; r=np.linalg.norm(d,axis=2); g=-d/r[:,:,None]**3
    psi=np.einsum('aui,ai->au',G,z); H=h+np.einsum('pa,aui->pui',1/r,G); dH=np.einsum('pax,aui->puix',g,G)
    P=np.einsum('pa,au->pu',1/r,psi); dP=np.einsum('pax,au->pux',g,psi)
    A=H[:,:2]; det=A[:,0,0]*A[:,1,1]-A[:,0,1]*A[:,1,0]
    iA=np.stack([np.stack([A[:,1,1],-A[:,0,1]],-1),np.stack([-A[:,1,0],A[:,0,0]],-1)],1)/det[:,None,None]
    ze=np.einsum('pij,pj->pi',iA,P[:,:2]); dz=np.einsum('pij,pjx->pix',iA,dP[:,:2]-np.einsum('pujx,pj->pux',dH[:,:2],ze))
    dchi=np.einsum('puix,pi->pux',dH,ze)+np.einsum('pui,pix->pux',H,dz)-dP
    e=eta(G.shape[1]-2); S=np.einsum('u,pui,puj->pij',e,H,H); B=np.cross(dz[:,0],dz[:,1])
    return (np.einsum('pij,pix,pjx->p',S,dz,dz),-2*flip*(om(Gs,X,p,d,r)*B).sum(1),(dchi[:,2:]**2).sum((1,2)),(g.sum(1)*B).sum(1)),det*np.prod(r,1)/np.prod(1+r,1)
def becke(X,nr,nt):
    """nodes, weights for int d^3p"""
    x,w=np.polynomial.legendre.leggauss(nr); R=rab(X); n=len(X); P=[];W=[]
    ct,wt=np.polynomial.legendre.leggauss(nt); ph=np.arange(2*nt)*np.pi/nt+.1; st=np.sqrt(1-ct**2)
    dirs=np.stack([np.outer(st,np.cos(ph)),np.outer(st,np.sin(ph)),np.outer(ct,np.ones(2*nt))],-1).reshape(-1,3); wd=np.outer(wt,np.full(2*nt,np.pi/nt)).ravel()
    for a in range(n):
        L=min(R[a][R[a]>0])*.5 if n>1 else 1.; rr=L*(1+x)/(1-x); wr=w*2*L/(1-x)**2*rr**2
        p=X[a]+(rr[:,None,None]*dirs[None]).reshape(-1,3); r=np.linalg.norm(p[:,None]-X[None],axis=2); c=np.ones((len(p),n))
        for i in range(n):
            for j in range(n):
                if i!=j:
                    u=(r[:,i]-r[:,j])/R[i,j]
                    for _ in range(3): u=1.5*u-.5*u**3
                    c[:,i]*=.5*(1-u)
        P.append(p); W.append(np.outer(wr,wd).ravel()*c[:,a]/c.sum(1))
    return np.concatenate(P),np.concatenate(W)
def bipolar(X,N):
    """two centres: r1,r2=a(xi+-eta); axisymmetric integrand (phi integral = 2 pi).  Corners use a Duffy map."""
    x,w=np.polynomial.legendre.leggauss(N); x=(x+1)/2; w=w/2; s,t=[q.ravel() for q in np.meshgrid(x,x,indexing='ij')]; W=np.outer(w,w).ravel()
    xi=np.r_[1+s,1+s*t,1/s+1]; v=np.r_[s*t,s,t]; j=np.r_[W*s,W*s,W/s**2]; xi=np.r_[xi,xi]; et=np.r_[1-v,v-1]; j=np.r_[j,j]
    D=X[1]-X[0]; a=np.linalg.norm(D)/2; e=D/(2*a); f=np.cross(e,[.3,.5,.8]); f/=np.linalg.norm(f)
    return X.mean(0)+np.outer(a*xi*et,e)+np.outer(a*np.sqrt((xi**2-1)*(1-et**2)),f), 2*np.pi*a**3*(xi**2-et**2)*j
def check(Gs,h,X,z,nodes):
    p,w=nodes; t=np.zeros(4); lo,hi=np.inf,-np.inf
    for q,k in zip(np.array_split(p,1+len(p)//40000),np.array_split(w,1+len(p)//40000)):
        D,det=dens(Gs,h,X,z,q); t+=[float(k@y) for y in D]; lo=min(lo,det.min()); hi=max(hi,det.max())
    return 2*np.pi*z.ravel()@bigM(Gs,h,X)@z.ravel(),t,lo*hi>0
def boost(rng,m,s):
    from scipy.linalg import expm
    K=np.zeros((2+m,2+m)); K[:2,2:]=rng.normal(size=(2,m))*s; return expm(K+K.T)
def charge(rng,k,m):
    B=boost(rng,m,.6)
    if k=='B': g=np.zeros((2+m,2)); g[:2]=rng.normal(size=(2,2)); g[2:]=rng.normal(size=(m,2))*.3; g=B@g; return g if np.linalg.eigvalsh(T(g,g)).min()>.05 else charge(rng,k,m)
    if k=='b':                                      # zero-entropy, still independent: T(G,G) of rank one
        n=np.r_[1.,0,1,np.zeros(m-1)]; u=np.r_[0,1.,np.zeros(m)]; return B@np.outer(n,rng.normal(size=2))+B@np.outer(u,rng.normal(size=2))
    a=rng.uniform(0,2*np.pi); y=rng.normal(size=m); y/=np.linalg.norm(y); w=np.r_[np.cos(a),np.sin(a),y*(1 if k=='P' else .4)]
    return np.outer(w,rng.normal(size=2))*(1 if k=='P' else .7)          # P: null w ; W: (w,w)>0, left out by the author
def solve_h(rng,Gs,X,good,tries=400):
    """h from the Denef equations; good=True asks M>=0, False asks M indefinite"""
    m=len(Gs[0])-2; n=len(Gs); r=rab(X); e=eta(m)
    A=np.array([np.stack([-2*e*G[:,1],2*e*G[:,0]],1).ravel() for G in Gs])    # <G,h> = A.h ; checked below
    b=-np.array([sum(sy(Gs[a],Gs[c])/r[a,c] for c in range(n) if c!=a) for a in range(n)])
    A=np.array([[sy(G,E.reshape(2+m,2)) for E in np.eye(2*(2+m))] for G in Gs]); h0=np.linalg.lstsq(A,b,rcond=None)[0]
    if np.abs(A@h0-b).max()>1e-8: return None
    U=np.linalg.svd(A)[2][np.linalg.matrix_rank(A):]
    for _ in range(tries):
        h=(h0+U.T@rng.normal(size=len(U))*10**rng.uniform(-.7,.8)).reshape(2+m,2)
        if np.linalg.eigvalsh(T(h,h)).min()<.05: continue
        l=np.linalg.eigvalsh(bigM(Gs,h,X))
        if good is None or (l[0]>-1e-9)==good and (good or l[0]<-.02*l[-1]): return h
def stu(v): A,B,C,D=v; return np.stack([(B+C)/2,(A-D)/2,(B-C)/2,(A+D)/2])      # BC-AD = ++--
def cub(q,P): return q*np.stack([stu(np.array([1,-P[1],-P[0],P[0]*P[1]])*c) for c in (1,-P[2])],1)
def flat5(rng,n):
    """n fluxed D6 centres in 5D flat space, l_I=1: choose q,P0,P1,positions and solve the bubble equations for P2"""
    q=rng.choice([-2.,-1,1,2],n); q[0]=1-q[1:].sum()
    if q[0]==0: return None
    X=rng.normal(size=(n,3)); r=rab(X)+np.eye(n); P=rng.normal(size=(n,2))*2.5; F=np.outer(q,q)*(P[:,None,0]-P[None,:,0])*(P[:,None,1]-P[None,:,1])/r
    L=F-np.diag(F.sum(1))-np.outer(q,q)+np.diag(q); rhs=np.array([q[a]*(q@P.sum(1)-P[a].sum()) for a in range(n)])
    y=np.linalg.lstsq(L,rhs,rcond=None)[0]; P=np.c_[P,y]; c=q@P.sum(1); Gs=[cub(q[a],P[a]) for a in range(n)]
    h=np.stack([stu([0,0,0,-1.]),stu([0,-1.,-1.,c])],1)
    return Gs,h,X
def mixed5(rng):
    """one black hole and one fluxed D6 in 5D flat space"""
    G1=charge(rng,'B',2); A=lambda g:g[1]+g[3]; G2=cub(1-A(G1)[0],rng.normal(size=3)); h=lambda c:np.stack([stu([0,0,0,-1.]),stu([0,-1.,-1.,c])],1)
    a=sy(G1+G2,h(0.)); b=sy(G1+G2,h(1.))-a; H=h(-a/b); r=-sy(G1,G2)/sy(G1,H)
    return ([G1,G2],H,np.array([[0,0,0],[0,.6*r,.8*r]])) if .05<r<20 else None
def report(tag,Gs,h,X,z,V=None):
    if V is not None:
        q=pts(X,np.random.default_rng(0),1500)                 # cheap test first: is H_+ invertible for this random Q?
        G0,h0=Gs,h
        for k in range(12):
            Gs=[V@G for G in G0]; h=V@h0; D=dens(Gs,h,X,z,q)[1]
            if D.min()*D.max()>0: break
            V=boost(np.random.default_rng(k),len(h)-2,.5)
        else: return False
    l=np.linalg.eigvalsh(bigM(Gs,h,X)); out=[]
    grids=[bipolar(X,80),bipolar(X,160)] if len(X)==2 else [becke(X,50,20),becke(X,80,32)]
    for g in grids:
        L,t,ok=check(Gs,h,X,z,g)
        if not ok: return False
        out.append((t[:3].sum()/L-1,(t[0]-t[1]+t[2])/L-1,t))
    print("%-22s eig %8.3f..%7.1f lhs %10.4f S %9.3f om %8.3f chi %9.3f | resid %8.1e -> %8.1e  (omega flipped %7.1e; grad f %7.0e)"%(tag,l[0],l[-1],L,*out[1][2][:3],out[0][0],out[1][0],out[1][1],out[1][2][3]),flush=True); return True
def identity(part):
    rng=np.random.default_rng(11+part)
    for kinds,m in [c for c in (("BB",2),("BB",3),("BP",2),("PP",2),("bP",3),("BW",2),("WP",3),("WW",2),("BBB",2),("BBP",3),("BPW",2),("PPP",2)) if len(c[0])-2==part]:
        for good in (True,False):
            for _ in range(600):
                n=len(kinds); X=rng.normal(size=(n,3)); 
                if min(rab(X)[np.triu_indices(n,1)])<.6: continue
                Gs=[charge(rng,k,m) for k in kinds]; h=solve_h(rng,Gs,X,good)
                if h is not None and report(kinds+" m=%d "%m+("M>=0" if good else "M indef"),Gs,h,X,rng.normal(size=(n,2)),boost(rng,m,.3)): break
            else: print(kinds,good,"none found")
    for tag,mk in [c for c in (("5D PP",lambda:flat5(rng,2)),("5D PPP",lambda:flat5(rng,3)),("5D BP",lambda:mixed5(rng))) if part==2]:
        for good in (True,False):
            for _ in range(4000):
                s=mk()
                if s is None or not .3<rab(s[2])[0,1]<5 or np.abs(np.array(s[0])).max()>25: continue
                l=np.linalg.eigvalsh(bigM(*s))
                if (l[0]>-1e-8*l[-1])!=good: continue
                if report(tag+(" M>=0" if good else " M indef"),*s,rng.normal(size=(len(s[0]),2)),boost(rng,2,.3)): break
            else: print(tag,good,"none found")
def author():
    """the author's own 18 cases, taken by rerunning energy.py's generator, integrated here"""
    import os; here=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,here); src=open(here+"/energy.py").read()
    src=src.replace("lhs=2*np.pi*z.ravel()@M","return g,hh,X,z,(t1-t2+t3)/(2*np.pi*z.ravel()@M@z.ravel())-1\n    lhs=2*np.pi*z.ravel()@M"); ns={"__name__":"x"}; exec(compile(src,"e","exec"),ns)
    for kind in ('bb','bd','dd'):
        r=np.random.default_rng(3); k=0
        while k<6:
            a=ns['run'](r,kind,160)
            if a is None: continue
            k+=1; g,h,X,z,res=a; o=[check(g,h,X,z,bipolar(X,N)) for N in (40,80,160)]
            p,_=bipolar(X,160); D=dens(g,h,X,z,p)[1]; print(kind,k,"author N=160: %8.1e | referee N=40,80,160:"%res,*["%8.1e"%(q[1][:3].sum()/q[0]-1) for q in o],"| det H+ min/max %.1e"%(np.abs(D).min()/np.abs(D).max()),"L=%.4g"%o[0][0],flush=True)
def score(Gs,h,X,p):
    """min over p of det S / (tr S)^2 signed by definiteness, and of (det S - w^2)/(tr S)^2"""
    G=np.array(Gs); d=p[:,None]-X[None]; r=np.linalg.norm(d,axis=2); H=h+np.einsum('pa,aui->pui',1/r,G); S=np.einsum('u,pui,puj->pij',eta(G.shape[1]-2),H,H)
    tr=S[:,0,0]+S[:,1,1]; dt=S[:,0,0]*S[:,1,1]-S[:,0,1]**2; w2=(om(Gs,X,p,d,r)**2).sum(1); lam=tr/2-np.sqrt((tr/2)**2-dt+1e-300)
    return (lam/np.abs(S).max((1,2))).min(),np.where(tr>0,(dt-w2)/tr**2,-1).min()
def pts(X,rng,N): 
    d=rng.normal(size=(N,3)); d/=np.linalg.norm(d,axis=1)[:,None]; return X[rng.integers(len(X),size=N)]+d*(np.abs(X-X.mean(0)).max()*10**rng.uniform(-3,2,N))[:,None]
def search(seed):
    import time; rng=np.random.default_rng(seed); t0=time.time(); tot=cl=0; best=[-9,-9]; good=[0,0]; hist=[]
    while time.time()-t0<55:
        n=rng.integers(2,5); m=rng.integers(1,4); X=rng.normal(size=(n,3))*[1,1,1] if rng.random()<.6 else np.c_[np.zeros((n,2)),rng.normal(size=n)]
        Gs=[charge(rng,k,m) for k in rng.choice(list("BPWb"),n)]; h=solve_h(rng,Gs,X,None,50)
        if h is None: continue
        l=np.linalg.eigvalsh(bigM(Gs,h,X)); a=score(Gs,h,X,pts(X,rng,600)); tot+=1
        if l[0]>-1e-9*l[-1]: good[0]+=1; good[1]+=a[1]<=0; continue
        if l[0]>-.02*l[-1]: continue
        if rng.random()<.6 and a[0]<-.3: continue
        cl+=1; p=pts(X,rng,600); s0=score(Gs,h,X,p)[0]; step=.2                 # climb: move charges, then re-solve near h
        def redo(Gs,X,h):
            r=rab(X); A=np.array([[sy(G,E.reshape(2+m,2)) for E in np.eye(2*(2+m))] for G in Gs]); b=-np.array([sum(sy(Gs[a],Gs[c])/r[a,c] for c in range(n) if c!=a) for a in range(n)])
            return h+np.linalg.lstsq(A,b-A@h.ravel(),rcond=None)[0].reshape(2+m,2)
        for it in range(500):
            G2=[]
            for G in Gs:
                u,s,v=np.linalg.svd(G)
                if s[1]<1e-9*s[0]:
                    w=u[:,0]*s[0]; c=T(w[:,None],w[:,None])[0,0]; w=w+step*rng.normal(size=2+m)*.5
                    if abs(c)<1e-9*s[0]**2: w[2:]*=np.linalg.norm(w[:2])/np.linalg.norm(w[2:])
                    G2.append(np.outer(w,v[0]+step*.5*rng.normal(size=2)))
                else: G2.append(G+step*rng.normal(size=G.shape)*np.abs(G).max()*.5)
            X2=X+step*rng.normal(size=X.shape)*.3; h2=redo(G2,X2,h+step*rng.normal(size=h.shape)*np.abs(h).max()*.5)
            if np.linalg.eigvalsh(T(h2,h2)).min()<.02*np.abs(T(h2,h2)).max() or any(np.linalg.eigvalsh(T(G,G)).min()<-1e-7*np.abs(G).max()**2 for G in G2): step=max(step*.97,1e-4); continue
            try: l=np.linalg.eigvalsh(bigM(G2,h2,X2))
            except AssertionError: continue
            if l[0]>-.02*l[-1]: continue
            s=score(G2,h2,X2,pts(X2,rng,100) if it%2 else p)[0]
            if s>s0:
                s=min(s,score(G2,h2,X2,pts(X2,rng,2500))[0])
                if s>s0: Gs,X,h,s0=G2,X2,h2,s; step=min(step*1.3,.5); continue
            step=max(step*.97,1e-4)
        f=score(Gs,h,X,pts(X,rng,40000)); hist.append(f[0]); best=[max(best[0],f[0]),max(best[1],f[1])]
        if f[0]>0: print("POSSIBLE COUNTEREXAMPLE to the I4-only converse",f,l,n,m,np.array(Gs).tolist(),h.tolist(),X.tolist())
    print("seed %d: %d solutions, %d with M>=0 (%d fail I4>w^2); %d climbs with M clearly indefinite: best min eigenvalue of S (scaled) %.2e, top five %s, best (I4-w^2)/tr^2 %.1e"%(seed,tot,*good,cl,best[0],np.sort(hist)[-5:].round(5),best[1]))
def refine(seed):
    rng=np.random.default_rng(seed); kinds=("BPW","BBB","bPW","BPP")[seed%4]
    while True:
        X=rng.normal(size=(3,3)); G=[charge(rng,c,2) for c in kinds]
        if min(rab(X)[np.triu_indices(3,1)])<.7: continue
        h=solve_h(rng,G,X,False,40)
        if h is None: continue
        q=pts(X,rng,1500); z=rng.normal(size=(3,2)); best=(0,)
        for j in range(60):
            V=boost(rng,2,.5); D=dens([V@g for g in G],V@h,X,z,q)[1]; c=np.abs(D).min()/np.abs(D).max()*(D.min()*D.max()>0)
            if c>best[0]: best=(c,V)
        if best[0]<3e-4: continue
        V=best[1]; o=[check([V@g for g in G],V@h,X,z,becke(X,a,b)) for a,b in ((50,20),(80,32),(110,46))]
        if o[2][2]: break
    print("refine",kinds,"cond %.0e lhs %.3f S %.1f om %.2f resid"%(best[0],o[0][0],o[2][1][0],o[2][1][1]),*["%.1e"%(y[1][:3].sum()/y[0]-1) for y in o])
def scan(seed):
    """random solutions, no climbing: does the sign of M agree with sampled I4 > w^2 ?"""
    import time; rng=np.random.default_rng(seed); t0=time.time(); c={}
    while time.time()-t0<50:
        n=rng.integers(2,5); m=rng.integers(1,4); X=rng.normal(size=(n,3)) if rng.random()<.6 else np.c_[np.zeros((n,2)),rng.normal(size=n)]
        Gs=[charge(rng,k,m) for k in rng.choice(list("BPWb"),n)]; h=solve_h(rng,Gs,X,None,50)
        if h is None: continue
        l=np.linalg.eigvalsh(bigM(Gs,h,X)); p=pts(X,rng,800); a=score(Gs,h,X,p); good=l[0]>-1e-9*l[-1]
        if not good and a[1]>0: a=score(Gs,h,X,pts(X,rng,200000))
        k=("M>=0" if good else "M indef","I4>w2" if a[1]>0 else "I4<=w2","I4>0" if a[0]>0 else "I4<=0"); c[k]=c.get(k,0)+1
        if not good and a[1]>0: print("mismatch?",l,a,n,m)
    print("scan",seed,c)
if __name__=="__main__":
    a=sys.argv[1:]; {"author":author}[a[0]]() if len(a)==1 else {"identity":identity,"search":search,"refine":refine,"scan":scan}[a[0]](int(a[1]))
