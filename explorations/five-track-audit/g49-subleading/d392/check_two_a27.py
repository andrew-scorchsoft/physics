"""Checks for TWO-A27.md: disc two-point function of two dilatons that both use vertex (A.27), one D(-1).  About a minute.
NUMERICAL.  Engine: Wick theorem written for this task (bc, eta-xi, phi, psi with closed index loops, so D is a parameter), changers
anywhere on the doubled plane, moving changers X -> X + xdot dxi, and vertical walls.  It shares no code with check_why_fail.py,
which is loaded at the end only to explain its -1,149,122.  Units: amplitude = -2 <V V>, so that (2.38) reads 8 + ...; s = p.k."""
import numpy as np, math, time; T0=time.time()
S2=2**.5
ORD={'b':0,'c':1,'eta':2,'deta':2,'dxi':2,'phi':3,'psi':4}
odd=lambda f:(f[2]%2==1) if f[0]=='phi' else True
class Kin:
    """only the invariants enter; lp.p=lk.k=1, all vectors null"""
    def __init__(s,pk,a=.7,b=.4,ll=.3,D=10):
        d={('p','k'):pk,('lp','p'):1.,('lk','k'):1.,('lp','k'):a,('lk','p'):b,('lp','lk'):ll}
        s.d={**d,**{(y,x):v for (x,y),v in d.items()}}; s.D=D; s.s=pk; s.a=a; s.b=b
    def dot(s,x,y): return s.d.get((x,y),0.)
def matchings(l):
    if not l: yield 1,[]; return
    for j in range(1,len(l)):
        for sg,m in matchings(l[1:j]+l[j+1:]): yield sg*(-1)**(j-1),[(l[0],l[j])]+m
def loops(K,m):
    """product of metric contractions; integer labels are summed indices, each present exactly twice"""
    val=1.; link={}; ends=[]
    e=[(a[2],b[2]) for a,b in m]
    used=[False]*len(e)
    for st in range(len(e)):
        if used[st]: continue
        # grow an open chain or a loop from edge st
        used[st]=True; L,R=e[st]
        grown=True
        while grown:
            grown=False
            if isinstance(L,int) and L==R: break
            for j in range(len(e)):
                if used[j]: continue
                for x,y in (e[j],e[j][::-1]):
                    if isinstance(R,int) and x==R: R=y; used[j]=True; grown=True; break
                    if isinstance(L,int) and x==L: L=y; used[j]=True; grown=True; break
                if grown: break
        if isinstance(L,int) and L==R: val*=K.D
        else: val*=K.dot(L,R)
        if val==0: return 0.
    return val
def corr(K,word):
    sg=1; w=list(word)
    for i in range(1,len(w)):
        j=i
        while j>0 and ORD[w[j-1][0]]>ORD[w[j][0]]:
            if odd(w[j-1]) and odd(w[j]): sg=-sg
            w[j-1],w[j]=w[j],w[j-1]; j-=1
    B=[f[1] for f in w if f[0]=='b'];C=[f[1] for f in w if f[0]=='c']
    F=[f for f in w if f[0]=='phi']; ps=[f for f in w if f[0]=='psi']; ex=[f for f in w if ORD[f[0]]==2]
    if len(C)-len(B)!=3 or sum(f[2] for f in F)!=-2 or len(ps)%2: return 0.
    et=[f for f in ex if f[0]!='dxi'];dx=[f for f in ex if f[0]=='dxi']
    if len(et)!=len(dx): return 0.
    psi=0.
    for s_,m in matchings(ps):
        v=loops(K,m)
        if v:
            t=s_*v
            for a,b in m: t=t/(a[1]-b[1])
            psi=psi+t
    if np.isscalar(psi) and psi==0: return 0.
    r=sg*psi
    for q in (B,C):
        for i in range(len(q)):
            for j in range(i+1,len(q)): r=r*(q[i]-q[j])
    for b in B:
        for c in C: r=r/(b-c)
    for i in range(len(F)):
        for j in range(i+1,len(F)): r=r*(F[i][1]-F[j][1])**(-F[i][2]*F[j][2])
    if ex:
        t=0.
        for s_,m in matchings(ex):
            u=s_
            for f,g in m:
                if (f[0]=='dxi')==(g[0]=='dxi'): u=0; break
                e,x,o=(f,g,1) if g[0]=='dxi' else (g,f,-1)
                z=e[1]-x[1]; u=u*o*(1/z**2 if e[0]=='eta' else -2/z**3)
            if np.isscalar(u) and u==0: continue
            t=t+u
        r=r*t
    return r
def V(q,z,zb,free,lab,g=(1.,1.)):
    """words with cc~ first; psi~ -> -psi.  free: (A.27)/sqrt8; else (A.28)"""
    l={'p':'lp','k':'lk'}[q]
    f=lambda c,a,b:(-c/8**.5,[('phi',z,-1),('psi',z,a),('phi',zb,-1),('psi',zb,b)])
    o=[f(1,lab,lab)]
    if free: o+=[(g[0]/8**.5,[('phi',z,-2),('dxi',z,0),('eta',zb,0)]),(g[1]/8**.5,[('phi',zb,-2),('dxi',zb,0),('eta',z,0)])]
    else: o+=[f(-1,q,l),f(-1,l,q)]
    return o
def X(p,y):
    """list of (coef, word); matter part with momentum contraction; the double contraction handled in amp()"""
    o=[(1.,[('c',p,0),('dxi',p,0)])]
    o+=[(S2*.5*(1/(p-1j)-1/(p+1j)),[('phi',p,1),('psi',p,'p')]),(S2*.5*(1/(p-1j*y)-1/(p+1j*y)),[('phi',p,1),('psi',p,'k')])]
    return o
def Fb(p): return [('b',p,0),('phi',p,2)]
def Xall(p,y,other=None):
    # b e^{2phi} deta + d(b e^{2phi} eta); derivative exact up to aliasing, 10 points on a small circle
    dist=np.min([np.abs(p-q) for q in (1j,-1j,1j*y,-1j*y)]+([np.abs(p-other)] if other is not None else []),axis=0); r=.04*dist
    o=X(p,y)+[(1.,Fb(p)+[('deta',p,0)])]
    for j in range(10):
        d=r*np.exp(2j*np.pi*(j+.2)/10); o.append((1/(10*d),Fb(p+d)+[('eta',p+d,0)]))
    return o
def amp(K,fr,y,x1,x2,v1=0.,v2=0.,mode='bulk',sig=1.,g=(1.,1.)):
    """mode bulk: <B X(x1) X(x2) V V> + sig*(v1 dxi(x1) X(x2)+ v2 X(x1) dxi(x2)) V V ; mode 'w1' : <dxi(x1) X(x2) V V>, 'w2' likewise. KN included"""
    Va=V('p',1j,-1j,fr[0],1,g);Vb=V('k',1j*y,-1j*y,fr[1],2,g); ca=[('c',1j,0),('c',-1j,0)]
    cb=[('c',1j*y,0),('c',-1j*y,0)]; z=1j*y
    A1=Xall(x1,y,x2);A2=Xall(x2,y,x1); d1=[(1.,[('dxi',x1,0)])]; d2=[(1.,[('dxi',x2,0)])]
    dbl=[(S2*S2*.5/(x1-x2)**2,[('phi',x1,1),('psi',x1,3),('phi',x2,1),('psi',x2,3)])]
    pr=lambda P,Q:[(a*b,u+w) for a,u in P for b,w in Q]
    jobs=[]
    if mode=='bulk':
        for c,w in pr(A1,A2)+dbl: jobs+=[(c*1j,w,[cb[1]]),(c*1j,w,[cb[0]])]     # b contour on V2: velocities +i,-i
        if np.any(v1): jobs+=[(c*v1*sig,w,cb) for c,w in pr(d1,A2)]
        if np.any(v2): jobs+=[(c*v2*sig,w,cb) for c,w in pr(d2,A1)]
    elif mode=='w1': jobs=[(c,w,cb) for c,w in pr(d1,A2)]
    else: jobs=[(c,w,cb) for c,w in pr(d2,A1)]
    t=0.
    for c,w,cc in jobs:
        for a,u in Va:
            for b,q in Vb: t=t+c*a*b*corr(K,w+ca+u+cc+q)
    return t*((1-y)/(1+y))**K.s
def gl(n,a=-1.,b=1.):
    t,w=np.polynomial.legendre.leggauss(n); return (a+b)/2+(b-a)/2*t,w*(b-a)/2
def ringset(s1,s2,y,N,rf):
    u=(1-y)/(1+y); e=rf*np.exp(2j*np.pi*(np.arange(N)+.37)/N); du=-2/(1+y)**2
    x1=1j*s1*(1+u*e)/(1-u*e); x2=1j*s2*y*(1+u*e)/(1-u*e)
    return x1,x2,1j*s1*2*e*du/(1-u*e)**2,1j*s2*(1+u*e)/(1-u*e)+1j*s2*y*2*e*du/(1-u*e)**2
def ringbulk(K,fr,y,s1,s2,N=20,rf=.2,**k):
    x1,x2,v1,v2=ringset(s1,s2,y,N,rf); n=np.ones((N,N))
    return amp(K,fr,y,x1[:,None]*n,x2[None,:]*n,v1[:,None],v2[None,:],sig=1.,**k).mean()
def ringpath(a,sd,y0,y,rf,n=28,m=36):
    """sd*i*y0 puncture; entry on the side facing a"""
    u=(1-y)/(1+y); f=lambda e:1j*sd*y0*(1+u*e)/(1-u*e); df=lambda e:1j*sd*y0*2*u/(1-u*e)**2
    th=np.linspace(0,2*np.pi,721); t0=th[np.argmin(abs(f(rf*np.exp(1j*th))-a))]; b=f(rf*np.exp(1j*t0))
    # log-spaced panels towards the ring, whose size can be tiny
    L=abs(b-a); q=abs(f(rf)-1j*sd*y0); k=max(1,int(np.ceil(np.log2(L/q)/1.5))); ed=np.r_[0,1-2.**(-1.5*np.arange(1,k)),1]
    Z=[];WW=[]
    for l,h in zip(ed[:-1],ed[1:]): t,w=gl(n,l,h); Z.append(a+(b-a)*t);WW.append(w*(b-a))
    t,w=gl(m,0,2*np.pi); e=rf*np.exp(1j*(t+t0)); Z.append(f(e)); WW.append(w*(1-t/2/np.pi)*df(e)*1j*e)
    return np.concatenate(Z),np.concatenate(WW)
def wallto(K,fr,y,A,B,s1,s2,rf=.2,N=20,order=12,**k):
    """move changers from fixed points (A,B) to rings (s1,s2)."""
    x1,x2,_,_=ringset(s1,s2,y,N,rf); z1,w1=ringpath(A,s1,1.,y,rf); z2,w2=ringpath(B,s2,y,y,rf); g=np.ones
    if order==12:
        r=(amp(K,fr,y,z1,B+0*z1,mode='w1',**k)*w1).sum()
        return r+(amp(K,fr,y,x1[:,None]*g((1,len(z2))),z2[None,:]*g((N,1)),mode='w2',**k)*w2).sum(1).mean()
    r=(amp(K,fr,y,A+0*z2,z2,mode='w2',**k)*w2).sum()
    return r+(amp(K,fr,y,z1[None,:]*g((N,1)),x2[:,None]*g((1,len(z1))),mode='w1',**k)*w1).sum(1).mean()
# closed forms in dI/du = u^s R(u)
def anti(c,K,u):
    """antiderivative from analytic continuation (0 at u=0)"""
    s=K.s; r=sum(v*u**(s+n+1)/(s+n+1) for n,v in c.items())
    t,w=gl(60,0,1); # -8s int u^{s+1}/(1-u^2): substitute 
    x=u*(1-(1-t)**2); r+=-8*s*np.sum(w*u*2*(1-t)*x**(s+1)/(1-x*x)) if s>-.9 else 0
    return r
def form(K,fr,same):
    s,a,b=K.s,K.a,K.b
    if fr==(1,1): return {-5:7/4*(4-s),-3:3.5*(s-2),-1:-39/4*s} if same else {-1:7/4*s,1:-3.5*(s+2),3:7/4*(s+4)}
    if fr==(1,0): return {-1:(-8-2*b)*s} if same else {-1:-2*b*s}
    f=(3+a*b+K.d['lp','lk']*s)/4
    return {-3:(2-s)*f,-1:s*(-8-2*(a+b)+f)} if same else {1:(s+2)*f,-1:-s*(2*(a+b)+f)}
R=lambda c,K,u:sum(v*u**n for n,v in c.items())-8*K.s*u/(1-u*u)

def log_part(s,y0):
    """(2.38) without its e term at finite cut y0 = lambda^-2:  8s int u^{s-1}(1+u^2)/(1-u^2) du = 8 - 8s(psi(1+s/2)+gamma+log 4y0) + O(y0)"""
    u0=(1-y0)/(1+y0); t,w=gl(400,0,1); x=1-(1-t)**2; u=u0*x; J=np.sum(w*u0*2*(1-t)*u**(s+1)/(1-u*u)); return 8*u0**s+16*s*J
def ok(n,a,b,tol):
    print(f'[{time.time()-T0:5.1f}s] {n}: {complex(a).real:.8g} against {complex(b).real:.8g}',flush=True); assert abs(a-b)<tol,(n,a,b)
pts=np.array
def main():
    # 1. closure and the moving-changer term, by Stokes (neither is assumed)
    K=Kin(1.3,a=.7,b=-.35); t,w=gl(100,0,1); a,x2=-.8+1.4j,1.7-.6j; xb=lambda y:.9+1j*y*.3; h=2e-3; y=.45
    def W(y,g): z=a+(xb(y)-a)*t; return (amp(K,(1,1),y,z,x2+0*z,mode='w1',g=g)*w).sum()*(xb(y)-a)
    def gap(sig,g): return abs(amp(K,(1,1),y,pts(xb(y)),pts(x2),.3j,0.,sig=sig,g=g)-amp(K,(1,1),y,pts(a),pts(x2),g=g)-(8*(W(y+h,g)-W(y-h,g))-W(y+2*h,g)+W(y-2*h,g))/12/h)
    e=gap(1,(1,1)); ok('Stokes with a moving changer, both (A.27)',e,0,1e-5)
    print('   must fail: wrong moving term %.2g, ghost sign flipped %.2g, one ghost coefficient 0.9 %.2g'%(gap(-1,(1,1)),gap(1,(1,-1)),gap(1,(.9,1))))
    assert min(gap(-1,(1,1)),gap(1,(1,-1)),gap(1,(.9,1)))>1e-2
    # 2. integrand on circles about the punctures: closed forms in u=(1-y)/(1+y), dI = u^s R(u) du
    for s,a,b,ll in ((.7,.7,-.35,.3),(2.2,-.4,.9,-.6),(3.,1.,.4,.2)):
        K=Kin(s,a,b,ll)
        for fr in ((1,1),(1,0),(0,0)):
            m=0
            for sm in (1,-1):
                for u in (.25,.6): y=(1-u)/(1+u); m=max(m,abs(ringbulk(K,fr,y,1,sm,N=20)/u**s*2/(1+u)**2/R(form(K,fr,sm>0),K,u)-1))
            assert m<1e-8,(fr,s,m)
            c=lambda q,K=K,fr=fr:sum(v/(s+n+1) for n,v in form(K,fr,q).items())   # continued constant, apart from the log term
            want=(0 if fr[0] else -2*a)+(0 if fr[1] else -2*b)
            assert abs(c(True)+8-want)<1e-9 and abs(c(False)-want)<1e-9
    print('closed forms hold for 2, 1, 0 uses of (A.27) at three kinematic points; constants -8 (same side), 0 (opposite), l terms only from (A.28)')
    # the ring radius does not matter: no collision
    K=Kin(3.); y=.25; v=[ringbulk(K,(1,1),y,1,1,N=28,rf=r) for r in (.1,.2,.3)]; ok('same-side integrand, circle radius .1/.3 against .2',max(abs(v[0]-v[1]),abs(v[2]-v[1])),0,1e-5)
    # 3. kappa^1 coupling, either side
    hh=1e-4; gk=[]
    for sd in (1,-1):
        e=.2*np.exp(2j*np.pi*(np.arange(16)+.37)/16); x=1j*sd*(1+e)/(1-e); tt=0
        for free in (1,0):
            tt=0
            for cx,wx in Xall(x,1e9):      # the momentum terms do not contribute
                for cv,wv in V('p',1j,-1j,free,1): tt=tt+cx*cv/hh*corr(K,wx+[('c',1j,0),('c',-1j,0)]+wv+[('c',-hh/2,0),('c',hh/2,0),('phi',0.,-2),('dxi',0.,0)])
            ok(f'<X V kappa^1>, side {sd:+d}, '+('(A.27)' if free else '(A.28)'),np.mean(tt),-sd*8**.5,1e-5)
        gk.append(np.mean(tt).real)
    # 4. changers at fixed points far from every puncture, all walls explicit, both wall orders
    y1=.45
    for s,y0 in ((.7,.002),(2.2,.002),(3.,.002)):
        K=Kin(s,.3,.2); u0,u1=[(1-q)/(1+q) for q in (y0,y1)]; near=anti(form(K,(1,1),False),K,u1)   # opposite circles from y1 to y=1
        for A,B in ((2.3+.45j,-1.7-.25j),(-1.1+1.6j,1.9-.8j)):
            t,w=gl(40,np.log(y0),np.log(y1)); yy=np.exp(t); fx=sum(amp(K,(1,1),q,pts(A),pts(B))*q*ww for q,ww in zip(yy,w)); res={}
            for s2 in (1,-1):
                for o in (12,21) if s2==1 else (12,):
                    tot=fx+wallto(K,(1,1),y1,A,B,1,-1,order=o)-wallto(K,(1,1),y0,A,B,1,s2,order=o)+near; ex=.5*gk[0]*gk[0 if s2==1 else 1]
                    res[s2,o]=(tot,ex); ok(f's={s} changers {A},{B} -> side {s2:+d} order {o}: bulk + walls, against the circle form at the same cut',tot,anti(form(K,(1,1),s2>0),K,u0),1e-7)
                    lim=2*sum(v/(s+n+1) for n,v in form(K,(1,1),s2>0).items())+2*ex; ok('      R as the cut goes to zero',-lim-8,0,1e-6)
                    assert abs(-2*(tot+ex)-log_part(s,y0))<20*s*y0     # finite-cut remainder, O(lambda^-2)
            print('      bulk alone',np.round(fx,3),' R at this cut: side-averaged %.1e; without kappa^1, same side %.3f'%((-res[1,12][0]-res[-1,12][0]-log_part(s,y0)).real,(-2*res[1,12][0]-log_part(s,y0)).real))
    K=Kin(.7,.3,.9); y0=.002; A,B=2.3+.45j,-1.7-.25j; t,w=gl(40,np.log(y0),np.log(y1))
    fx=sum(amp(K,(1,0),q,pts(A),pts(B))*q*ww for q,ww in zip(np.exp(t),w)); tot=fx+wallto(K,(1,0),y1,A,B,1,-1)-wallto(K,(1,0),y0,A,B,1,-1)+anti(form(K,(1,0),False),K,(1-y1)/(1+y1))
    ok('one (A.27), same method: R = 4 l_k.p',-2*(tot+.5*gk[0]*gk[1])-log_part(.7,y0),4*.9,2e-2)
    K=Kin(.7,D=9); c=[ringbulk(K,(1,1),.3,1,-1,N=16)/ringbulk(Kin(.7),(1,1),.3,1,-1,N=16)]; print('   must fail: D=9 changes the integrand by the factor',np.round(c[0].real,3)); assert abs(c[0]-1)>1e-2
    # 5. the old engine
    from pathlib import Path
    src=(Path(__file__).resolve().parent/'check_why_fail.py').read_text(); old={}; exec(src.split('# 1. engine')[0],old)
    i=src.index('def a2dd'); exec(src[i:src.index("ok('A2 dd, l and l")].replace('I8(3.','I8(SP'),old); yg=old['ygrid']
    def run(s,n=9,N=12):
        old['p'],old['k'],_,_=old['kin'](s); P,Q=old['p'],old['k']; old['SP']=s; old['ygrid']=lambda y0,_:yg(y0,n)
        old['KN']=lambda y:((1-y)/(1+y))**s; old['P_']=lambda y:[(P,1j,-1j),(Q,1j*y,-1j*y)]
        return old['a2dd'](old['VD'](P),old['VD'](Q),N=N)
    def pred(s,n=9):
        K=Kin(s); Y,w=yg(1/900.,n); u=(1-Y)/(1+Y); return -np.sum(w*u**s*(R(form(K,(1,1),True),K,u)+R(form(K,(1,1),False),K,u))*2/(1+Y)**2)-old['I8'](s,1/900.)
    ok('old engine, p.k=3, 12 angles',run(3.),-1149122.16,50); ok('   our closed form on its own nodes (its angular limit)',pred(3.),-1149174.25,.1)
    ok('old engine, twice the nodes near y=1',run(3.,18)/pred(3.,18),1,1e-2); print('   growth with nodes',pred(3.,9),pred(3.,18),pred(3.,36))
    ok('old engine, unchanged, p.k=4.5 (integral converges)',run(4.5),0,1e-3)
    print('all checks passed in %.0f s'%(time.time()-T0))
if __name__=='__main__': main()
