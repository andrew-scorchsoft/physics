"""D390 RAISED-LEG: the changer jump where a D3 photon meets a raised w+ on {w+,w,w+,w,photon,wave}, and the D(-1)-edge cut.
alpha'=2, h=0.  python3 check_raised_leg.py (about 35 s);  --long reruns the table of RAISED-LEG.md (about 20 minutes).
Every raised vertex is c V_0 + eta e^phi V_-1, so moving a changer from point i to p gives d< (xi(i)-xi(p)) ... >."""
import os, sys, time, itertools, types
os.environ.setdefault('OMP_NUM_THREADS','1'); sys.dont_write_bytecode=True
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); T0=time.time()
import long_w2chi2_wave as F4
S4=F4.S; Geo,Gam,DM,tgen,slash,W4,F0,Gul,Uu,Dd=F4.Geo,F4.Gam,F4.DM,F4.tgen,F4.slash,F4.W4,F4.F0,F4.Gul,F4.Uu,F4.Dd
E10=np.eye(10)+0j; K0v=np.zeros(10)+0j; ex=lambda f,n:f.reshape(f.shape+(1,)*n)
def say(*a): print(*a,' [%.0f s]'%(time.time()-T0),flush=True)
D5=lambda f,h:(8*(f(h)-f(-h))-(f(2*h)-f(-2*h)))/(12*h)
# ---------------------------------------------------------------- A. small disc {w+ at 0, w at oo, photon at 1, wave}
class Small:
    """'o' = w+ at 0, fields rescaled by zeta; a,b = wave halves, c = photon"""
    def __init__(s,ze,zb,q,k): s.n=len(ze); s.z={'a':ze,'b':zb,'c':np.ones(s.n,complex)}; s.K={'a':q,'b':DM*q,'c':2*k}
    def ff(s,i,j):
        if i=='o': return -1/(2*s.z[j]),0*s.z[j]
        if j=='o': return 1/(2*s.z[i]),0*s.z[i]
        u,v=s.z[i],s.z[j]; return (u*u+v*v)/(2*u*v*(u*u-v*v)),1/(u*u-v*v)
    def bb(s,i,j):
        if j=='o': i,j=j,i
        if i=='o': return 1/(2*s.z[j]**3),0*s.z[j]
        u,v=s.z[i],s.z[j]; d=(u*u-v*v)**2; return (u*u+v*v)/(2*u*v*d),1/d
    def mean(s,i,b):
        t=0
        for j,K in s.K.items():
            kn,kd=b[:4]@K[:4],b[4:]@K[4:]; v=s.z[j]
            if i=='o': t=t-kn/v; continue
            u=s.z[i]
            if i==j: t=t-kn/(2*u*u); continue
            d=u*u-v*v; t=t+kn*v/(u*d)+kd/d
        return t
    def sc(s,f):
        if not f: return np.ones(s.n,complex)
        t=np.zeros(s.n,complex); i,a=f[0]
        for r in range(1,len(f)):
            j,b=f[r]
            if i!=j: n,d=s.ff(i,j); t=t+(-1)**(r-1)*((a[:4]@b[:4])*n+(a[4:]@b[4:])*d)*s.sc(f[1:r]+f[r+1:])
        return t
    def spin(s,f):
        o=np.zeros((s.n,3),complex); w=lambda i:.5**.5 if i=='o' else 1/(2**.5*s.z[i])
        for i in range(len(f)):
            for j in range(i+1,len(f)): o+=((-1)**(j-i-1)*w(f[i][0])*w(f[j][0])*s.sc([x for r,x in enumerate(f) if r not in (i,j)]))[:,None]*S4.sd(f[i][1],f[j][1])
        return o
    def hf(s,b):
        if not b: return np.ones(s.n,complex)
        i,a=b[0]; t=s.mean(i,a)*s.hf(b[1:])
        for r in range(1,len(b)): j,c=b[r]; n,d=s.bb(i,j); t=t+((a[:4]@c[:4])*n+(a[4:]@c[4:])*d)*s.hf(b[1:r]+b[r+1:])
        return t
    def val(s,ops): return sum(s.hf(sum((c[0] for c in ch),[]))[:,None]*s.spin(sum((c[1] for c in ch),[])) for ch in itertools.product(*ops))
up=lambda p,L,K:[([(p,L)],[]),([],[(p,K),(p,L)])]
dn=lambda p,L:[([],[(p,L)])]
RW=[([('o',E10[m])],[('o',E10[m])]) for m in range(4)]
def small(z,zb,q,k,ep,e):
    """matter with which legs raised: 0 P,A,B (known answer) 1 P,w+,B 2 P,w+,A 3 w+,A,B 4 B only 5 A only 6 P 7 w+"""
    ze,zd=np.sqrt(z),np.sqrt(zb); s=Small(ze,zd,q,k); P,p=up('c',ep,2*k),dn('c',ep); o=[0]*8
    for n in range(10):
        L,R=e[:,n]+0j,DM*E10[n]; a,A,b,B=dn('a',L),up('a',L,q),dn('b',R),up('b',R,DM*q)
        for i,ops in enumerate(([P,A,B],[P,RW,a,B],[P,RW,A,b],[p,RW,A,B],[p,a,B],[p,A,b],[P,a,b],[p,RW,a,b])): o[i]=o[i]+s.val(ops)
    kn=(-(ze-zd)**2/(4*ze*zd))**(q[:4]@q[:4])*((ze-1)*(zd-1)/((ze+1)*(zd+1)))**(2*(k@q)); return [kn[:,None]*x for x in o]
# ---------------------------------------------------------------- B. four-w disc
def two_ok(p,pp,ph,pb):
    """covariant version of F4.two: the w labels contract through U^T p-slash, not p-slash"""
    X=slash(p)[:2,2:]@F4.iD; Y=slash(pp)[:2,2:]@F4.iD; A=(-(ph[2]*pb[0]),ph[0]*pb[2]); B=(pb[1],-ph[1]); r=0
    for l in (0,1):
        for m in (0,1): r=r+F4.ex5(A[l]*B[m])*np.einsum('mp,ns,%s,%s->abcd'%(('ma,nc','mc,na')[l],('pb,sd','pd,sb')[m]),X,Y,Uu,Uu,Dd,Dd)
    return r
OLD=(F4.two,F4.NRM)
def engine(fixed):
    F4.two=two_ok if fixed else OLD[0]; F4.NRM=F4._nrm() if fixed else OLD[1]
Lup=np.array([G[:2,2:]@np.linalg.inv(Dd) for G in Gam])              # psi^m = Lup[m,a,a'] chi_a chi~_a'
def num(D,n,N):
    """doublet block: sign * prod over equal spins of z_ij (the overall prod z_ij^(-1/2) is supplied outside)"""
    o=np.zeros((N,)+(2,)*n,complex)
    for s in itertools.product((0,1),repeat=n):
        if 2*sum(s)==n:
            t=np.ones(N,complex)*(-1)**sum(s[i]>s[j] for i in range(n) for j in range(i+1,n))
            for i in range(n):
                for j in range(i+1,n):
                    if s[i]==s[j]: t=t*D[i][j]
            o[(slice(None),)+s]=t
    return o
class Seg:
    """Segment for the changer on w1+ jumping to a contour, the eta coming from slot 'c' (photon) or 'a','b' (wave halves).
    w1 and the slot are in picture -1, w3 and the other slots raised.  In the units of F4.density."""
    def __init__(s,g,slot,x0=None,u=None,q=None,k=None,ep=None):
        s.g,s.slot,s.q,s.k,s.ep=g,slot,q,k,ep; x=g.m; s.wave=u is not None; s.ph=x0 is not None; N=s.N=len(u) if s.wave else 1; s.P={}; s.mom={}
        if s.ph: s.P['c']=np.broadcast_to(np.asarray(x0,complex),(N,))
        if s.wave: s.P['a']=np.asarray(u,complex); s.P['b']=np.conj(s.P['a']); s.mom={'a':q,'b':DM*q}
        if s.ph and k is not None: s.mom['c']=2*k
        s.w,s.J,s.zi={},{},{}; s.o=np.ones(N,complex); s.base={}; s.b3=None
        for i,p in s.P.items(): S,C,D=g.scd(p); s.J[i]=2*x*S*C*D; s.zi[i]=(x*S*S,-x*C*C,-D*D); s.w[i]=tuple(s.J[i]/v for v in s.zi[i])
    def d(s,i,j): return F4.dz(s.g,s.P[i],s.P[j])
    def rat(s,i,j): return s.J[i]/s.d(i,j)
    def b1(s,pt):                                                      # <S1 psi(pt) S2 S3' S4>
        if pt not in s.base:
            c0,cx,c1=s.zi[pt]; o=s.o; R=num([[0,-c0,-s.g.m*o,-o],[0,0,cx,-o],[0,0,0,-o],[0]*4],4,s.N); L=num([[0,c1],[0,0]],2,s.N)
            s.base[pt]=-np.sqrt(2/s.g.m)*np.einsum('mpr,npc,nerbd->nmebcd',Lup,L,R,optimize=True)/ex(s.J[pt],5)
        return s.base[pt]
    def cor(s,Js,pt,v):                                                # currents (i,A,B)=(A.psi)(B.psi)(i) by Ward identity
        if not Js: return np.einsum('m,nmebcd->nebcd',v[:4],s.b1(pt))
        (i,A,B),rest=Js[0],Js[1:]; T=tgen(A,B); F=s.cor(rest,pt,v); r=lambda C:A*(B@C)-B*(A@C); out=0
        for j,ax,M in ((0,-4,T[2:,2:]),(1,-3,T[2:,2:]),(2,-2,T[:2,:2])): out=out+ex(s.w[i][j],4)*np.moveaxis(np.tensordot(F,M,axes=([F.ndim+ax],[0])),-1,ax)
        out=out+ex(s.rat(i,pt),4)*s.cor(rest,pt,r(v[:4]))
        for n,(j,C,E) in enumerate(rest):
            oth=rest[:n]+rest[n+1:]; z=s.rat(i,j); lv=-(A@C)*(B@E)+(A@E)*(B@C)
            out=out+ex(-lv*z*s.rat(j,i),4)*s.cor(oth,pt,v)+ex(z,4)*(s.cor(rest[:n]+[(j,r(C),E)]+rest[n+1:],pt,v)+s.cor(rest[:n]+[(j,C,r(E))]+rest[n+1:],pt,v))
        return out
    def pair(s,p,pp,v):                                                # (z_a-z_b) <p.psi(a) pp.psi(b) v.psi(c) S S S' S>
        if s.b3 is None:
            z,o=s.zi,s.o; ca,cb,ab=s.d('c','a'),s.d('c','b'),s.d('a','b')
            L=num([[0]+[-z[i][2] for i in 'cab'],[0,0,ca,cb],[0,0,0,ab],[0]*4],4,s.N)
            R=num([[0,-z['c'][0],-s.g.m*o,-o,-z['a'][0],-z['b'][0]],[0,0,z['c'][1],-o,ca,cb],[0,0,0,-o,-z['a'][1],-z['b'][1]],[0,0,0,0,o,o],[0]*5+[ab],[0]*6],6,s.N)
            s.b3=(L,R,ca*cb*s.J['c']*s.J['a']*s.J['b'])
        X,Y,Z=[np.einsum('m,mpr->pr',y[:4],Lup) for y in (v,p,pp)]
        return 2*np.sqrt(2/s.g.m)*np.einsum('pr,st,uv,ncpsu,nerbdtv->nebcd',X,Y,Z,s.b3[0],s.b3[1],optimize=True)/ex(s.b3[2],4)
    def bosons(s):
        g=s.g; P=dict(s.P); P['3']=np.full(s.N,g.c3,complex); P['1']=np.zeros(s.N,complex); Z={}
        def ZP(i,j,sg):
            if (i,j,sg) not in Z: Z[i,j,sg]=g.zP(P[i]+sg*P[j])
            return Z[i,j,sg]
        def mean(i,b):
            t=np.zeros(s.N,complex)
            for j,K in s.mom.items():
                n,d=b[:4]@K[:4],b[4:]@K[4:]
                if n==0 and d==0: continue
                if i==j: z2=ZP(i,i,1)[0]; t=t-n*z2+d*z2; continue
                m,p=ZP(i,j,-1)[0],ZP(i,j,1)[0]; t=t+n*(m-p)+d*(m+p)
            return t
        def bb(i,j,a,b): m,p=ZP(i,j,-1)[1],ZP(i,j,1)[1]; n,d=a[:4]@b[:4],a[4:]@b[4:]; return n*(m+p)+d*(m-p)
        return mean,bb,lambda i,j:ZP(i,j,-1)[1]+ZP(i,j,1)[1]
    def nahm(s):                                                       # Koba-Nielsen factor
        g=s.g; u=s.P['a']; ln=g.lnabs; q=s.q; e=(q[:4]@q[:4])*(ln(u-np.conj(u))-ln(2*u))
        if s.ph and s.k is not None: x0=s.P['c']; e=e+(s.k[:4]@q[:4])*(ln(u-x0)-ln(u+x0)+ln(u-np.conj(x0))-ln(u+np.conj(x0)))
        return ex(np.exp(e),4)
    def val(s,pol):
        g=s.g; mean,bb,pl=s.bosons(); M3=np.stack([mean('3',e) for e in E10[:4]],1); sl=s.slot; tot=0
        def scal(o):
            if not o: return np.ones(s.N,complex)
            (i,b),r=o[0],o[1:]; return mean(i,b)*scal(r)+sum(bb(i,r[n][0],b,r[n][1])*scal(r[:n]+r[n+1:]) for n in range(len(r)))
        def bos(ops): return scal(ops)[:,None]*M3+sum((scal(ops[:n]+ops[n+1:])*pl('3',i))[:,None]*b[:4] for n,(i,b) in enumerate(ops))
        def add(B,F):
            nonlocal tot; tot=tot+np.einsum('nk,nebcd,kcf->nebfd',B,F,Gul,optimize=True)
        phv=[([],[])]
        if s.ph and sl!='c': phv=[([('c',s.ep)],[])]+([([],[('c',2*s.k[:4],s.ep[:4])])] if s.k is not None and abs(s.k).max()>0 else [])
        if not s.wave: add(bos([]),s.cor([],'c',s.ep))
        else:
            q=s.q; Dq=DM*q; ps=-s.rat('a','b')*s.rat('b','a'); qp,Dp=q[:4],Dq[:4]
            for (wt,L,R),(bo,fe) in itertools.product(pol,phv):
                Rt=DM*R
                if sl=='c':
                    c0=lambda J:s.cor(J,'c',s.ep); ja,jb=('a',qp,L[:4]),('b',Dp,Rt[:4])
                    add(wt*bos([('a',L),('b',Rt)]),c0([])); add(wt*bos([('b',Rt)]),c0([ja])); add(wt*bos([('a',L)]),c0([jb]))
                    F=c0([ja,jb])+ex((-(q[4:]@Dq[4:])*(L[4:]@Rt[4:])+(q[4:]@Rt[4:])*(L[4:]@Dq[4:]))*ps,4)*c0([])
                    for s1,pv,nv in ((1,qp,L[4:]),(-1,L[:4],q[4:])):
                        for s2,pw,nw in ((1,Dp,Rt[4:]),(-1,Rt[:4],Dq[4:])):
                            if nv@nw: F=F-s1*s2*(nv@nw)*ex(ps,4)*s.pair(pv,pw,s.ep)
                    add(wt*bos([]),F)
                else:
                    o_,v,A,B=('b',L,Dq,Rt) if sl=='a' else ('a',Rt,q,L); r=ex(s.rat(o_,sl),4)
                    add(wt*bos([(o_,B)]+bo),s.cor(fe,sl,v)); add(wt*bos(bo),s.cor([(o_,A[:4],B[:4])]+fe,sl,v)+r*(B[4:]@v[4:])*s.cor(fe,o_,A)-r*(A[4:]@v[4:])*s.cor(fe,o_,B))
            tot=tot*s.nahm()
        return -2*np.sqrt(2*g.m)*ex(1-s.zi[sl][0]/g.m,4)*tot           # ghosts: <(xi(0)-contour) eta(z)> and e^phi factors
class Edge(Seg):
    """both wave halves in picture -1, w1,w3 raised, photon i eps.dX at k=0: matter of the changer wall at a D(-1) edge"""
    def val(s,pol):
        g=s.g; mean,bb,pl=s.bosons(); M1,M3=[np.stack([mean(i,e) for e in E10[:4]],1) for i in '13']; T=2*(W4.ellipe(g.m)/g.K-g.m1); v=lambda i:pl(i,'c')[:,None]*s.ep[:4]
        B=mean('c',s.ep)[:,None,None]*(T*np.eye(4)+M1[:,:,None]*M3[:,None,:])+v('1')[:,:,None]*M3[:,None,:]+M1[:,:,None]*v('3')[:,None,:]; F=0
        ph={i:[w/abs(w) for w in s.zi[i]] for i in 'ab'}
        for wt,L,R in pol: Rt=DM*R; F=F+wt*(F4.two(L[:4],Rt[:4],ph['a'],ph['b'])/F4.NRM+(L[4:]@Rt[4:])*F0[None])/ex(s.d('a','b'),4)
        return np.einsum('nmk,nabcd,mae,kcf->nebfd',B,F,Gul,Gul,optimize=True)*s.nahm()
def edge_flux(g,Y,x0,q,pol,ep,h,n=7):
    """finite part, as X->0, of the normal flux at u=X+iY when half the changers of the wave jump to a contour round it"""
    t=np.arange(1,n+1.); u=h*t+1j*Y; x=g.m; f=lambda v:x*g.scd(v)[0]**2; J=lambda v:(lambda r:2*x*r[0]*r[1]*r[2])(g.scd(v)); a,b,zc=f(u),f(np.conj(u)),f(1j*Y)
    ha=(b-x)/(a-x)*(1-(a-b)/(zc-b)); hb=(a-x)/(b-x)*(1-(b-a)/(zc-a)); F=.25*ex(J(u)*ha-J(np.conj(u))*hb,4)*Edge(g,'a',x0,u,q,K0v,ep).val(pol)
    return np.einsum('j,j...->...',np.linalg.inv(np.vander(t,n,increasing=True)/t[:,None])[1],F)
def edge_total(g,x0,q,pol,ep,scale,n=10):
    """int_0^{K'} dY of edge_flux, power divergences at the corners dropped"""
    Kp=g.Kp; l=min(g.K,Kp)/2; x_,_=F4.roots_legendre(n); t=.5*(x_+1); N=[];W=[]
    def end(d): return d*t,np.linalg.solve(np.vander(t,n,increasing=True).T,np.array([-1.,np.log(d/l)]+[1/(j-1.) for j in range(2,n)])/d)*(d*t)**2
    d,e=.3*min(scale,l),.3*l; y,w=end(d); N.append(y);W.append(w); y,w=end(e); N.append(Kp-y);W.append(w); lo=d
    while lo<Kp-e-1e-12:
        hi=min(2*lo,Kp-e,lo+.4*Kp); hi=Kp-e if Kp-e-hi<.2*lo else hi; y,w=F4.gl(n,lo,hi); N.append(y);W.append(w); lo=hi
    return sum(w*edge_flux(g,y,x0,q,pol,ep,.02*min(y,Kp-y,g.K,3*scale)) for y,w in zip(np.concatenate(N),np.concatenate(W)))
# ---- integrals
def quad(g,x0,dens,gg,a,n):
    P,W=F4.nodes(g.K,g.Kp,x0,a,gg,min(g.K,g.Kp)/2,n); return -sum(np.tensordot(W[i:i+2000],dens(P[i:i+2000]),(0,0)) for i in range(0,len(P),2000))/(4*np.pi)
def recut(g,x0,dens,n=15,nX=7):
    """(D(-1) edges cut at one fixed X everywhere) minus (F4.nodes: cut at fixed angle near the four corners). D ~ c(r)/(r phi): adds int c log r dr"""
    P=[];M=[]; t=np.arange(1,nX+1.); V=np.linalg.inv(np.vander(t,nX,increasing=True)/t[:,None]**2)[1]; x_,_=F4.roots_legendre(n); tt=.5*(x_+1); iV=np.linalg.inv(np.vander(tt,n,increasing=True))
    for x1,x2,y1,y2,v,_ in F4.tiles(g.K,g.Kp,x0):
        if v is None or v==4: continue
        vx,vy=[(0,0),(g.K,0),(g.K,g.Kp),(0,g.Kp)][v]; L=y2-y1; sx=1 if v in (0,3) else -1; sy=1 if v in (0,1) else -1; l=np.log(L)
        wt=np.array([((l/(j-1)-1/(j-1)**2) if j!=1 else .5*l*l)/L for j in range(n)])@iV
        for ti,wi in zip(tt,wt): r=L*ti; h=.02*min(r,abs(x0-vx) if vy==0 else r); P.append(vx+sx*h*t+1j*(vy+sy*r)); M.append(wi*r*r*h)
    P=np.array(P); D=dens(P.ravel()).reshape(P.shape+(2,)*4); return -np.einsum('i,j,ij...->...',np.array(M),V,D)/(4*np.pi)
def grid(g,d,n):
    ed=[d]
    while ed[-1]<g.K/2: ed.append(ed[-1]*2.5 if ed[-1]*4<g.K/2 else g.K/2)
    X,W=[np.concatenate(v) for v in zip(*[(np.exp(y),w*np.exp(y)) for y,w in (F4.gl(n,np.log(a),np.log(b)) for a,b in zip(ed[:-1],ed[1:]))])]; return np.r_[X,g.K-X],np.r_[W,W]
def vmap(g,x0):
    A=[];B=[]
    for s in (5,6,7): k,ep=F4.photon(s); A.append(S4.sd(k,ep)); B.append(Seg(g,'c',x0,None,None,k,ep).val(None)[0].ravel())
    return np.linalg.solve(np.array(A),np.array(B)).T
def run(p,la,ref,seed,dm=.1,n=8,nx=5,ratio=1.5):
    """(wave - rule)/unmarked for [F on w+, F on w, sym x sym, singlet q.eps]: bulk in F4's cut, bulk in one cut, segment, total"""
    g=Geo(p); d=dm*min(g.K,g.Kp); a=.1*la*la; q,l,pol,k,ep=F4.kin2(a,seed,beta=ratio*a,ref=ref); r=S4.rule(q,k,ep,S4.Dil(q,l)); F=S4.sd(k,ep); gg=a+2*(k[:4]@q[:4]).real; A=B=U=0; sh=lambda L,f:(L@f).reshape(2,2,2,2)
    for x,w in zip(*grid(g,d,nx)): D=lambda u:F4.density(g,u,q,pol,x,k,ep); L=F4.Lmap(g,x); A=A+w*(quad(g,x,D,gg,a,n)-sh(L,r-F)); B=B+w*recut(g,x,D); U=U+w*sh(L,F)
    D=lambda u:Seg(g,'c',d,u,q,k,ep).val(pol); L=vmap(g,d); V=quad(g,d,D,gg,a,n)+recut(g,d,D)-sh(L,r-F); u=F4.proj(U+sh(L,F)); s=max(abs(u[1]).max(),abs(u[2]).max())
    return np.array([[abs(F4.proj(M)[i]).max()/s for i in (1,2,3,0)] for M in (A,A+B,V,A+B+V)])
def covariance(f,vecs):
    r=np.random.default_rng(1); A,B=r.normal(size=4),r.normal(size=4); T=tgen(A,B)[2:,2:]; rot=lambda v:np.r_[A*(B@v[:4])-B*(A@v[:4]),np.zeros(6)]; h=1e-4
    o=(f([v+h*rot(v) for v in vecs])-f([v-h*rot(v) for v in vecs]))/(2*h); F=f(vecs)
    for ax in (1,2,3,4): o=o+np.moveaxis(np.tensordot(F,T,axes=([ax],[0])),-1,ax)
    return abs(o).max()/abs(F).max()
if __name__=='__main__':
    rng=np.random.default_rng(3); c_=lambda n:rng.normal(size=n)+1j*rng.normal(size=n)
    # 1. small disc: ghosts fix every coefficient to +-1
    q,k,ep=S4.q,S4.k,S4.ep; w0=rng.normal(size=10)+0j; Pm=E10-np.outer(w0/(w0@q),q); T_=rng.normal(size=(10,10)); e=Pm@(T_+T_.T)@Pm.T/2
    z=np.array([.7+.9j,1.6+.4j,-.6+.8j,1.9+1.1j,-2.+.3j]); zb=z.conj(); f=lambda i,c=None:(D5(lambda t:(c(z+t) if c else 1+0*z)[:,None]*small(z+t,zb,q,k,ep,e)[i],1e-3),D5(lambda t:(c(zb+t) if c else 1+0*z)[:,None]*small(z,zb+t,q,k,ep,e)[i],1e-3)); o=small(z,zb,q,k,ep,e); m=max(abs(x).max() for x in o[:4])
    za=lambda z:z; zo=lambda z:1-z
    i1=-o[1]+f(4,za)[0]+f(4,za)[1]+f(6)[1]-o[0]; i2=-o[1]-f(4,zo)[0]-f(4,zo)[1]+f(7)[1]-o[3]; i3=o[0]-f(4)[0]-f(5)[1]-o[3]
    er=[abs(x).max()/m for x in (i1,i2,i3)]; assert max(er)<1e-9
    say('1 small disc, changer moved a->w+, a->photon, w+->photon: density difference = d(segment), coefficients +-1, error',['%.0e'%x for x in er])
    # 2. index error in the mixed correlator of both wave engines
    g=Geo(.45); u=np.array([.31*g.K+.42j*g.Kp,.7*g.K+.2j*g.Kp]); q,l,pol,k,ep=F4.kin2(.3,beta=.4); r=np.random.default_rng(2); a1,a2=r.normal(size=10)+0j,r.normal(size=10)+0j; x0=.45*g.K; cv=[]
    for ok in (0,1): engine(ok); cv.append(covariance(lambda v:F4.density(g,u,v[0],[(1,v[1],v[2])],x0,v[3],v[4]),[q,a1,a2,k,ep]))
    cs=[covariance(lambda v:Seg(g,sl,x0,u,v[0],v[3],v[4]).val([(1,v[1],v[2])]),[q,a1,a2,k,ep]) for sl in 'abc']; assert cv[0]>.1 and max(cv[1:]+cs)<1e-5
    say('2 SO(4) covariance of the W4F density: as published %.1f, corrected %.0e; segments %.0e'%(cv[0],cv[1],max(cs)))
    # 3. wave near the raised w+: D = d(segment) up to less singular terms (coefficient exactly 1 for both halves)
    er=[]; x0=.5*g.K
    for rho in (.01,.001):
        u=rho*g.Kp*np.exp(1j*np.array([.3,.8,1.2])); h=1e-3*rho*g.Kp; f=lambda sl,i:D5(lambda t:Seg(g,sl,x0,u+i*t,q,k,ep).val(pol),h); D=F4.density(g,u,q,pol,x0,k,ep)
        er.append(abs(D-.5*(f('a',1)-1j*f('a',1j)+f('b',1)+1j*f('b',1j))).max()/abs(D).max())
    assert er[1]<.01 and er[1]<.15*er[0]; say('3 wave -> raised w+: leading density minus d(segment), |u|=.01,.001:',np.round(er,4))
    # 4. D(-1) edges: log coefficient = +-4 q.dX(Y), and the changer wall there
    q,l,pol,k,ep=F4.kin2(1e-5,3); x0=.3*g.K; T=2*(W4.ellipe(g.m)/g.K-g.m1); m=min(g.K,g.Kp); t=np.arange(1,8.); iV=np.linalg.inv(np.vander(t,7,increasing=True)/t[:,None]**2)[1]; er=0
    bb=lambda a,b:(g.zP(np.array(a-b+0j))[1]+g.zP(np.array(a+b+0j))[1])[()]
    for X0,sx in ((0,1),(g.K,-1)):
        for Y in np.array([.15,.35,.8])*g.Kp:
            y=X0+1j*Y; M=bb(y,x0)*(q[:4]@ep[:4])*T*np.eye(4)+bb(0,y)*bb(g.c3,x0)*np.outer(q[:4],ep[:4])+bb(0,x0)*bb(g.c3,y)*np.outer(ep[:4],q[:4]); R=sx*4*np.einsum('mk,abcd,mae,kcf->ebfd',M,F0,Gul,Gul)
            c=np.einsum('j,j...->...',iV,F4.density(g,X0+sx*.004*m*t+1j*Y,q,pol,x0,K0v,ep))*.004*m; er=max(er,abs(c-R).max()/abs(R).max())
    Lf=edge_total(g,x0,q,pol,ep,x0); Rt=edge_total(g,g.c3-x0,q,pol,ep,m).transpose(2,3,0,1); er2=abs(Lf-Rt).max()/abs(Lf).max(); assert er<1e-4 and er2<1e-3
    say('4 D(-1) edges: coefficient of 1/X is +-4 q.dX(Y), the position tadpole, error %.0e; changer walls of the two edges cancel to %.0e'%(er,er2))
    # 5. main test
    if '--long' in sys.argv:
        print('p ref seed delta/m lambda | columns [F on w+, F on w, sym, q.eps]: bulk (old cut) | bulk (one cut) | segment | total')
        for a in ((.45,'tangent',3,.1,.2),(.45,'tangent',3,.1,.1),(.45,'tangent',3,.05,.1),(.45,'normal',7,.1,.1),(.45,'normal',7,.1,.05),(.1,'tangent',3,.1,.2),(.1,'tangent',3,.1,.1),(.1,'tangent',3,.1,.05),(.1,'normal',7,.1,.1)):
            o=run(a[0],a[4],a[1],a[2],a[3],10); print(*a,'|',' | '.join(str(np.round(x,4)) for x in o),flush=True); assert a[4]>.1 or o[3].max()<.02
    # exact toy: f=h1(Y)/X-h2(Y)/(K-X), whose one-cut value is log K (int h1-int h2)
    PL=np.polynomial.polynomial; h1=PL.polymul([0,0,1],PL.polypow([g.Kp,-1],2)); h2=PL.polymul(h1,[.3,.9]); I=lambda h:PL.polyval(g.Kp,PL.polyint(h)); ty=lambda u:ex(PL.polyval(u.imag,h1)/u.real-PL.polyval(u.imag,h2)/(g.K-u.real),4)*np.ones((1,2,2,2,2))
    want=-np.log(g.K)*(I(h1)-I(h2))/(4*np.pi); raw=quad(g,x0,ty,1e-4,1e-4,12)[0,0,0,0]; fix=raw+recut(g,x0,ty)[0,0,0,0]; assert abs(fix-want)<1e-5 and abs(raw-want)>1e-3
    say('5a cut correction on a toy with a known answer: exact %.5f, old nodes %.5f, one cut %.5f'%(want,raw,fix))
    # n=8 is needed: on n=7 the total is 0.03 (grid error), on n=8,9,10,12,14 it is 0.007, 0.0125, 0.0147, 0.0148, 0.0148 (0.0065 on delta/2).  0.02 is the limit fixed beforehand.
    o=run(.45,.1,'normal',7,.1,8,4); say('5b p=.45, lambda=.1, normal l; over the largest unmarked entry [F on w+, F on w, sym, q.eps]:'); [print('   ',n_,np.round(x,4)) for n_,x in zip(('bulk, cut as in W2CHI2-WAVE','bulk, one cut everywhere   ','photon segment             ','total                      '),o)]
    assert o[3].max()<.02 and o[0][0]>1 and o[1][3]>.3
    # 6. xi1 vertex {w+,w,xi1,photon,wave}: phi charge of the segment.  xi1 ~ c dc dxi e^{-2phi}
    best=max(sum((-1,-1,-2))+x for x in (0,1)); assert best==-3          # photon: cV_0 (0) or eta e^phi V_-1 (+1); wave halves V_0 only
    both=max(-5+x+y for x in (0,1) for y in (0,1)); assert both==-3      # photon and one wave half jump together
    for t in (.1,.05):                                                 # its W2F-type matter has no 1/X term at O(lambda)
        q,l,_,k,ep=F4.kin2(.1*t*t,3,beta=.15*t*t); X=.01*np.arange(1,8); ze=.3*np.exp(1j*(np.pi/2-X)); N=small(ze**2,np.conj(ze)**2,q,k,ep,S4.Dil(q,l))[0]
        c=abs(np.linalg.solve(np.vander(X,7,increasing=True)/X[:,None]**2,N)[1]).max()/abs(S4.sd(k,ep)).max(); assert c<4*t*t
    say('6 xi1 vertex: segment has phi charge at most -3, needs -2, so it is zero; 1/X over unmarked %.4f at lambda=.05'%c)
    say('all assertions passed')
