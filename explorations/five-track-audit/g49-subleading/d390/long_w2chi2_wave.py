"""D390 W2CHI2-WAVE: engine and long run for the W4F disc {w+,w,w+,w, D3 photon, closed wave}.
alpha'=2, h=0, both w+ raised, photon raised, both wave halves raised. Imported by check_w2chi2_wave.py.
Reuses the theta geometry of check_w4_wave.py and the W2F photon rule of check_soft_photon_disk.py."""
import numpy as np, sys, os, time, types
from scipy.special import roots_legendre
HERE=os.path.dirname(os.path.abspath(__file__)); SRC=os.path.join(HERE,'check_w4_wave.py')
_s=open(SRC).read(); W4=types.ModuleType('w4'); exec(compile(_s[:_s.index('# ---- 1. integrand')],SRC,'exec'),W4.__dict__)
Geo,Gam,CC,DM,tgen,slash=W4.Geo,W4.Gam,W4.CC,W4.DM,W4.tgen,W4.slash
Uu=CC[:2,:2]; Dd=CC[2:,2:]; F0=np.einsum('ac,bd->abcd',Uu,Dd); Gul=np.array([G[:2,2:] for G in Gam])
iU,iD=np.linalg.inv(Uu),np.linalg.inv(Dd)
ex5=lambda f:f[:,None,None,None,None]
def act(T,i,F):
    M=T[:2,:2] if i!=1 else T[2:,2:]; ax=i+1
    return np.moveaxis(np.tensordot(F,M,axes=([ax],[0])),-1,ax)
def two(p,pp,ph,pb):
    """<p.psi(z) pp.psi(zb) S^4> (z-zb), unnormalised; ph,pb phases of z-x_i"""
    # KNOWN SLIP, kept on purpose: the iU.T should not be here. check_raised_leg.two_ok is the repair, and its engine(1) swaps it in;
    # check_review_raised_leg.py compares the two. nodes() also mixes cuts of the 1/X term: use check_raised_leg.recut.
    X=iU.T@slash(p)[:2,2:]@iD; Y=iU.T@slash(pp)[:2,2:]@iD
    A=(-(ph[2]*pb[0]),ph[0]*pb[2]); B=(pb[1],-ph[1]); r=0
    for l in (0,1):
        for m in (0,1):
            sL='ma,nc' if l==0 else 'mc,na'; sR='pb,sd' if m==0 else 'pd,sb'
            r=r+ex5(A[l]*B[m])*np.einsum('mp,ns,%s,%s->abcd'%(sL,sR),X,Y,Uu,Uu,Dd,Dd)
    return r
def _nrm():
    p=np.array([.3,.2,-.5,.7]); one=np.ones(1); t=two(p,p,[one*.6,one*-.2,one*-.4],[one*.6,one*-.2,one*-.4])[0]
    k=np.argmax(abs(F0)); n=(t.ravel()[k]/F0.ravel()[k])/(p@p)/(.6*.2*.4)
    assert abs(t-n*(.6*.2*.4)*(p@p)*F0).max()<1e-12; return n
NRM=_nrm()
def dz(g,u,v):
    """z(u)-z(v) without cancellation at u~v"""
    a,_,_=g.scd(u-v); b,_,_=g.scd(u+v); s,c,_=g.scd(u); s2,c2,_=g.scd(v); x=g.m
    c,c2=c*c,c2*c2
    return x*a*b*np.where(abs(c)<.5,g.m1+x*(c+c2-c*c2),1-x*s*s*s2*s2)
def density(g,u,q,pol,x0=None,k=None,ep=None,wave=True,x0R=None):
    """(N,2,2,2,2) labels w1+,w2,w3+,w4; per d^2u dx0. pol=[(wt,L,R)]"""
    N=len(u) if wave else len(x0); u=np.asarray(u,complex) if wave else None; x=g.m; pts=[]   # boson points: name -> (u, momentum)
    ph=x0 is not None
    if ph: x0=np.broadcast_to(np.asarray(x0,complex),(N,))
    P={'1':0*np.ones(N,complex),'3':g.c3*np.ones(N,complex)}; mom={}
    if wave: P['a']=u; P['b']=np.conj(u); mom['a']=q; mom['b']=DM*q
    if ph: P['c']=x0; mom['c']=2*k
    sh=np.where(x0.imag>.5*g.Kp,-1j*np.pi/g.K,0) if ph else 0
    Zc={}
    def ZP(i,j,s):                                   # zeta,P at u_i + s u_j
        if (i,j,s) not in Zc: Zc[i,j,s]=g.zP(P[i]+s*P[j])
        return Zc[i,j,s]
    def mean(i,b):
        t=0
        for j,kk in mom.items():
            n,d=b[:4]@kk[:4],b[4:]@kk[4:]
            if n==0 and d==0: continue
            if i==j: z2=ZP(i,i,1)[0]; t=t-n*z2+d*z2; continue
            m,p=ZP(i,j,-1)[0],ZP(i,j,1)[0]; t=t+n*(m-p)+d*(m+p)
            if j=='c': t=t+n*sh
        return t
    def bb(i,j,a,b):
        if i=='1' and j=='3': return (a[:4]@b[:4])*2*(W4.ellipe(g.m)/g.K-g.m1)
        m,p=ZP(i,j,-1)[1],ZP(i,j,1)[1]; n,d=a[:4]@b[:4],a[4:]@b[4:]; return n*(m+p)+d*(m-p)
    E4=np.eye(10)[:4]+0j
    M1=np.stack([mean('1',e)*np.ones(N) for e in E4],1); M3=np.stack([mean('3',e)*np.ones(N) for e in E4],1); T13=bb('1','3',E4[0],E4[0])
    mc={}
    def bos(ops):                                    # Hafnian with the two raised w+ open: (N,4,4)
        def vec(pt,i,b):
            if (pt,i) not in mc: m,p=ZP(pt,i,-1)[1],ZP(pt,i,1)[1]; mc[pt,i]=m+p
            return mc[pt,i][:,None]*b[:4][None]
        # explicit sum: choose partner of tau1 and tau3
        def scal(o):
            if not o: return np.ones(N,complex)
            (i,b),rest=o[0],o[1:]; t=mean(i,b)*scal(rest)
            for r in range(len(rest)): t=t+bb(i,rest[r][0],b,rest[r][1])*scal(rest[:r]+rest[r+1:])
            return t
        s0=scal(ops); out=s0[:,None,None]*(T13*np.eye(4)[None]+M1[:,:,None]*M3[:,None,:])
        n=len(ops)
        for r in range(n):
            s=scal(ops[:r]+ops[r+1:])[:,None,None]; a=vec('1',*ops[r]); b=vec('3',*ops[r])
            out=out+s*(a[:,:,None]*M3[:,None,:]+M1[:,:,None]*b[:,None,:])
            for t in range(n):
                if t!=r: out=out+scal([ops[m] for m in range(n) if m not in (r,t)])[:,None,None]*a[:,:,None]*vec('3',*ops[t])[:,None,:]
        return out
    # fermion geometry
    sn,cn,dn={},{},{}; w={}; JAC={}; PH={}
    for i in [n for n in 'abc' if n in P]:
        s,c,d=g.scd(P[i]); zu=2*x*s*c*d; w[i]=(zu/(x*s*s),zu/(-x*c*c),zu/(-d*d)); JAC[i]=zu
        PH[i]=[v/abs(v) for v in (s*s,-c*c,-d*d)]
    D={}
    def rat(i,j):                                    # zu_i/(z_i-z_j)
        if (i,j) not in D: d=dz(g,P[i],P[j]); D[i,j]=JAC[i]/d; D[j,i]=-JAC[j]/d
        return D[i,j]
    one=np.broadcast_to(F0,(N,2,2,2,2))
    def cor(Js):                                     # currents: list of (pt,A,B) -> tensor
        if not Js: return one
        (i,A,B),rest=Js[0],Js[1:]
        T=tgen(A,B); G=cor(rest); out=sum(ex5(w[i][s])*act(T,s,G) for s in range(3))
        for r,(j,C,E) in enumerate(rest):
            oth=rest[:r]+rest[r+1:]; z=rat(i,j)
            lv=-(A@C)*(B@E)+(A@E)*(B@C)
            if lv: out=out+ex5(-lv*z*rat(j,i))*cor(oth)
            # (A.psi)(B.psi) acting on C and E as vectors
            C2=A*(B@C)-B*(A@C); E2=A*(B@E)-B*(A@E)
            out=out+ex5(z)*(cor(rest[:r]+[(j,C2,E)]+rest[r+1:])+cor(rest[:r]+[(j,C,E2)]+rest[r+1:]))
        return out
    def pair(p,pp,Js):                               # <p.psi(a) pp.psi(b) J..> (z-zb) -> normalised to p.pp F0 at coincidence
        if not Js: return two(p,pp,PH['a'],PH['b'])/NRM
        (i,A,B)=Js[0]; G=pair(p,pp,[]); T=tgen(A,B)
        out=sum(ex5(w[i][s])*act(T,s,G) for s in range(3))
        r=lambda v: A*(B@v)-B*(A@v)
        return out+ex5(rat(i,'a'))*pair(r(p),pp,[])+ex5(rat(i,'b'))*pair(p,r(pp),[])
    fv=[([],[])]
    if ph and ep is not None: fv=[([('c',ep)],[]),([],[('c',2*k[:4],ep[:4])])]
    tot=0
    def add(B,F):
        nonlocal tot; tot=tot+np.einsum('nmk,nabcd,mae,kcf->nebfd',B,F,Gul,Gul,optimize=True)
    if wave:
        ps=-rat('a','b')*rat('b','a')                # zu zub/(z-zb)^2
        fc={}
        def C(key,f):
            if key not in fc: fc[key]=f()
            return fc[key]
        for wt,L,R in pol:
            Rt=DM*R; Dq=DM*q
            for bo,fe in fv:
                pfe=[(c,A,B) for c,A,B in fe]
                if L is None:                        # right-moving half only, for the Ward test
                    add(wt*bos([('b',Rt)]+bo),cor(pfe)); add(wt*bos(bo),cor([('b',Dq[:4],Rt[:4])]+pfe)); continue
                add(wt*bos([('a',L),('b',Rt)]+bo),cor(pfe))
                add(wt*bos([('b',Rt)]+bo),cor([('a',q[:4],L[:4])]+pfe))
                add(wt*bos([('a',L)]+bo),cor([('b',Dq[:4],Rt[:4])]+pfe))
                G=cor([('a',q[:4],L[:4]),('b',Dq[:4],Rt[:4])]+pfe)
                lv=-(q[4:]@Dq[4:])*(L[4:]@Rt[4:])+(q[4:]@Rt[4:])*(L[4:]@Dq[4:])
                if lv: G=G+ex5(lv*ps)*cor(pfe)
                for s1,pv,nv in ((1,q[:4],L[4:]),(-1,L[:4],q[4:])):
                    for s2,pw,nw in ((1,Dq[:4],Rt[4:]),(-1,Rt[:4],Dq[4:])):
                        c=nv@nw
                        if c: G=G-s1*s2*c*ex5(ps)*pair(pv,pw,pfe)
                add(wt*bos(bo),G)
        a=(q[:4]@q[:4]); ln=lambda v:g.lnabs(v)
        e=a*(ln(u-np.conj(u))-ln(2*u))
        if ph: e=e+(k[:4]@q[:4])*(ln(u-x0)-ln(u+x0)+ln(u-np.conj(x0))-ln(u+np.conj(x0)))   # |..|^{4 k.q}: lnabs = ln|theta|^2
        tot=tot*ex5(np.exp(e))
    else:
        for bo,fe in fv: add(bos(bo),cor(fe))
    return tot
def kin(a,seed=3,ref='tangent'):
    q,l,pol=W4.kin(a,seed,ref); return q,l,[(1,L,R) for L,R in pol]
def photon(seed=5,sc=1.):
    rng=np.random.default_rng(seed); cn=lambda n:rng.normal(size=n)+1j*rng.normal(size=n)
    k=np.zeros(10,complex); k[:3]=cn(3)/2; k[3]=np.sqrt(-(k[:3]@k[:3])); ep=np.zeros(10,complex); ep[:4]=cn(4); w0=np.r_[rng.normal(size=4),np.zeros(6)]; ep=ep-w0*(ep@k)/(w0@k)
    return k*sc,ep
def gl(n,a,b): x,w=roots_legendre(n); return .5*(b-a)*x+.5*(a+b),.5*(b-a)*w
def prod(n,d,s,even=False):
    """nodes y in (0,d), weights for the bare integrand y^s*(analytic); continued; s=-2 drops 1/delta, log delta"""
    x,_=roots_legendre(n); t=.5*(x+1); k=np.arange(n)
    if even: y=d*np.sqrt(t); return y,np.linalg.solve(np.vander(t,n,increasing=True).T,d**(s+1)/(s+1+2*k))*y**(-s)
    if s==-2: m=np.array([-1.,np.log(d)]+[1/(j-1.) for j in range(2,n)])/d
    else: m=d**(s+1)/(s+1+k)
    return d*t,np.linalg.solve(np.vander(t,n,increasing=True).T,m)*(d*t)**(-s)
def prod2(n,d,s,fr=.4):
    a,b=prod(n-1,fr*d,s,s!=-2); c,e=gl(n-2,fr*d,d); return np.r_[a,c],np.r_[b,e]
def tiles(K,Kp,x0):
    """quadtree; returns list of (x1,x2,y1,y2)"""
    V=[(0,0),(K,0),(K,Kp),(0,Kp)]+([(x0,0)] if x0 is not None else [])
    out=[]
    def rec(x1,x2,y1,y2):
        w,h=x2-x1,y2-y1; s=max(w,h); e=1e-12*K
        if w>1.5*h: m=.5*(x1+x2); rec(x1,m,y1,y2); rec(m,x2,y1,y2); return
        if h>1.5*w: m=.5*(y1+y2); rec(x1,x2,y1,m); rec(x1,x2,m,y2); return
        dist=sorted((np.hypot(max(x1-a,0,a-x2),max(y1-b,0,b-y2)),i) for i,(a,b) in enumerate(V))
        touch=[i for d,i in dist if d<e]; rest=[d for d,i in dist if d>=e]
        bad=len(touch)>1 or (rest and rest[0]<.6*s)
        edges=(y1<e,Kp-y2<e,x1<e,K-x2<e)
        if not touch:
            if sum(edges)>1: bad=True
            for on,d in zip(edges,(y1,Kp-y2,x1,K-x2)):
                if not on and d<.4*s: bad=True
        else:
            a,b=V[touch[0]]                          # other edges must be away
            for on,d,near in zip(edges,(y1,Kp-y2,x1,K-x2),(b<e,Kp-b<e,a<e,K-a<e)):
                if not near and (on or d<.4*s): bad=True
        if bad: m,n=.5*(x1+x2),.5*(y1+y2); [rec(*t) for t in ((x1,m,y1,n),(m,x2,y1,n),(x1,m,n,y2),(m,x2,n,y2))]
        else: out.append((x1,x2,y1,y2,touch[0] if touch else None,edges))
    xs=[0,K] if x0 is None else [0,x0,K]
    for a,b in zip(xs[:-1],xs[1:]): rec(a,b,0,Kp)
    return out
def nodes(K,Kp,x0,a,g,l,n=8):
    P=[];W=[]
    for x1,x2,y1,y2,v,ed in tiles(K,Kp,x0):
        w,h=x2-x1,y2-y1
        if v is None:
            if ed[0] or ed[1]: y,wy=prod2(n,h,2*a-2)
            elif ed[2] or ed[3]: y,wy=gl(n,0,h)
            else: y,wy=gl(n-1,0,h)
            if ed[2] or ed[3]: x,wx=prod2(n,w,-2)
            else: x,wx=gl(n-1,0,w)
            X=x1+x if not ed[3] else x2-x; Y=y1+y if not ed[1] else y2-y
            A,B=np.meshgrid(X,Y,indexing='ij'); P.append((A+1j*B).ravel()); W.append(np.outer(wx,wy).ravel()); continue
        vx,vy=[(0,0),(K,0),(K,Kp),(0,Kp),(x0,0)][v]; sx=1 if vx<=x1+1e-12*K else -1; sy=1 if vy<=y1+1e-12*K else -1
        for half in (0,1):                            # half 0: from the horizontal (D3) edge, 1: from the vertical line
            top=np.arctan2(h,w) if half==0 else np.arctan2(w,h); L=w if half==0 else h
            if half==0: p1,q1=prod(n,.5*top,2*a-2,True)
            elif v<4: p1,q1=prod(n,.5*top,-2)
            else: p1,q1=gl(n-2,0,.5*top)
            p2,q2=gl(n-2,.5*top,top); ph=np.r_[p1,p2]; wp=np.r_[q1,q2]
            for f,wf in zip(ph,wp):
                rm=L/np.cos(f); ang=f if half==0 else np.pi/2-f
                d_=.35*rm; x_,_=roots_legendre(n-1); t_=.5*(x_+1); j=np.arange(n-1)-1.; r1=d_*t_   # density*r^2(1-g) = c_-1/r + c_0 + c_1 r ...
                r2,w2=gl(n-1,d_,rm); iV=np.vander(t_,n-1,increasing=True).T
                if v<4: m_=np.where(j==0,np.log(d_/l),1/np.where(j==0,1,j)); w1=np.linalg.solve(iV,m_)*t_*r1**2
                else: m_=d_**(2*g)/(2*g+j); w1=np.linalg.solve(iV,m_)*t_*r1**(2-2*g)
                r=np.r_[r1,r2]; wr=np.r_[w1,w2*r2]
                P.append(vx+sx*r*np.cos(ang)+1j*(vy+sy*r*np.sin(ang))); W.append(wr*wf)
    return np.concatenate(P),np.concatenate(W)
def waveint(g,q,pol,x0=None,k=None,ep=None,n=8):
    """(-1/4pi) int d^2u of the marked density: mark D"""
    a=(q[:4]@q[:4]).real; gg=a+(2*(k[:4]@q[:4]) if x0 is not None else 0); l=min(g.K,g.Kp)/2
    P,W=nodes(g.K,g.Kp,x0,a,gg,l,n); I=0
    for i in range(0,len(P),2000):
        D=density(g,P[i:i+2000],q,pol,x0,k,ep); I=I+np.tensordot(W[i:i+2000],D,(0,0))
    return -I/(4*np.pi),len(P)
def kin2(a,seed=3,beta=None,ref='tangent',fseed=5):
    """q_par^2=a; photon k scaled with 2k.q=beta (alpha' k.q)"""
    rng=np.random.default_rng(seed); n,_=np.linalg.qr(rng.normal(size=(4,4)))
    q=np.zeros(10,complex); q[:4]=np.sqrt(a)*n[0]; q[4]=1j*np.sqrt(a); l=np.zeros(10,complex)
    if ref=='tangent': l[:4]=n[0]+1j*n[1]; l/=l@q
    else: l[4]=-1j; l[5]=1; l/=(l@q)
    E=np.eye(10)+0j; pol=[(1,E[i],E[i]) for i in range(5)]+([(5,E[5],E[5])] if ref=='tangent' else [(1,E[5],E[5]),(4,E[6],E[6])])+[(1,-q,l),(1,-l,q)]
    k,ep=photon(fseed)
    if beta is not None: k=k*(beta/(2*(k@q)))/np.sqrt(a)*np.sqrt(a)
    return q,l,pol,k,ep
def proj(A):
    di=np.linalg.inv(Dd); n=np.einsum('ebfd,fe,db->',np.einsum('abcd,mae,mcf->ebfd',F0,Gul,Gul),di,di)/1.
    aa=np.einsum('...ebfd,fe,db->...',A,di,di); sA=np.einsum('...ebfd,db->...ef',A,di); As=np.einsum('...ebfd,fe->...bd',A,di)
    S=(A+np.swapaxes(A,-4,-2)); S=(S+np.swapaxes(S,-3,-1))/4
    sy=lambda M:np.stack([M[...,0,0],M[...,1,1],(M[...,0,1]+M[...,1,0])/2],-1)
    return aa,sy(sA),sy(As),S
def Lmap(g,x0):
    V=[];Y=[]
    for s in (5,6,7):
        k,ep=photon(s); V.append(S.sd(k,ep)); A=density(g,None,np.zeros(10)+0j,None,np.array([x0+0j]),k,ep,wave=False)[0]; Y.append(A.ravel())
    return np.linalg.solve(np.array(V),np.array(Y)).T       # 16x3
SP=os.path.join(HERE,'check_soft_photon_disk.py'); _t=open(SP).read(); S=types.ModuleType('soft')   # W2F photon rule, from SOFT-PHOTON-DISK
exec(compile(_t[:_t.index('# 1. descent')]+_t[_t.index('def rule('):_t.index('U = abs(unit)')],SP,'exec'),S.__dict__)
def x0nodes(K,Kp,n=6):
    l=min(K,Kp)/2; d=.35*l; t=.5*(roots_legendre(n)[0]+1); j=np.arange(n)-1.
    m=np.where(j==0,np.log(d/l),1/np.where(j==0,1,j)); w=np.linalg.solve(np.vander(t,n,increasing=True).T,m)*t*(d*t)   # f*x0 = c_-1/x0 + c0 + c1 x0..; log dropped at l
    x2,w2=gl(n-1,d,l); X=np.r_[d*t,x2]; W=np.r_[w,w2]; X=np.r_[X,K-X]; W=np.r_[W,W]
    L=K-2*l
    if L>1e-9:
        ed=[0.]; h=1.2*l                              # pieces growing from both ends
        while ed[-1]+1.5*h<L/2: ed.append(ed[-1]+h); h*=2
        ed.append(L/2); ed=[*ed,*[L-e for e in ed[-2::-1]]]
        for u,v in zip(ed[:-1],ed[1:]): a,b=gl(n-1,l+u,l+v); X=np.r_[X,a]; W=np.r_[W,b]
    return X,W
def point(p,x,la,n,ratio=1.5,ref='tangent',seed=3):
    """(marked-rule) and unmarked, F on w / F on w+, at cross-ratio p and photon position x=x0/K"""
    a=.1*la*la; q,l,pol,k,ep=kin2(a,seed,beta=ratio*a,ref=ref); r=S.rule(q,k,ep,S.Dil(q,l))/la; F=S.sd(k,ep)/la; g=Geo(p)
    m=proj(waveint(g,q,pol,x*g.K,k,ep,n)[0]/la); L=Lmap(g,x*g.K); R=proj((L@(r-F)).reshape(2,2,2,2)); u=proj((L@F).reshape(2,2,2,2))
    s=max(abs(u[1]).max(),abs(u[2]).max()); Q=np.r_[q[:4],np.zeros(6)]; LA=np.array([proj(L[:,i].reshape(2,2,2,2))[1] for i in range(3)]).T
    return dict(As=abs(m[2]-R[2]).max()/s,rule=abs(R[2]).max()/s,S=abs(m[3]).max()/s,extra=np.linalg.solve(LA,m[1]-R[1])/(S.sd(Q,ep)/la)*abs(LA).max(),aa=m[0]/(Q@ep)*la)
def integrated(p,la,n,ratio=1.5,ref='tangent',seed=3):
    """the same, integrated over the photon position (power cuts at the corners, log dropped at half the shorter side)"""
    a=.1*la*la; q,l,pol,k,ep=kin2(a,seed,beta=ratio*a,ref=ref); r=S.rule(q,k,ep,S.Dil(q,l))/la; F=S.sd(k,ep)/la; g=Geo(p); X,W=x0nodes(g.K,g.Kp,6); M=0;R=0;U=0
    for x,w in zip(X,W):
        L=Lmap(g,x); M=M+w*waveint(g,q,pol,x,k,ep,n)[0]/la; R=R+w*(L@(r-F)).reshape(2,2,2,2); U=U+w*(L@F).reshape(2,2,2,2)
    M,R,U=proj(M),proj(R),proj(U); s=max(abs(U[1]).max(),abs(U[2]).max()); return [abs(M[2]-R[2]).max()/s,abs(M[1]-R[1]).max()/s,abs(M[3]).max()/s]
if __name__=='__main__':                                 # a few minutes, then about an hour for the x0 integrals; results in W2CHI2-WAVE.md
    print('pointwise in p and x0: p, x0/K, 2k.q/q_par^2, ref, lambda | (wave-rule)/unmarked, F on w | size of rule | sym x sym')
    for p,x,ra,ref in ((.3,.5,1.5,'tangent'),(.3,.5,1.5,'normal'),(.3,.5,6.,'tangent'),(.3,.15,1.5,'tangent'),(.3,.85,1.5,'tangent'),(.05,.5,1.5,'tangent'),(.9,.5,1.5,'tangent'),(.99,.5,1.5,'tangent')):
        for la in (.2,.1,.05): o=point(p,x,la,9,ra,ref); print(p,x,ra,ref,la,'| %.5f | %.3f | %.5f'%(o['As'],o['rule'],o['S']),flush=True)
    for p in (.1,.45,.9):
        for la in (.3,.2): print('x0-integrated',p,la,'F on w, F on raised w+, sym x sym',np.round(integrated(p,la,10),5),flush=True)
