"""Shared source states and lower-disk pieces (module; assertions live in the check_*.py scripts)."""
from wick import *
G=D531.geom
def gauss(lo,hi,n):
    g,w=np.polynomial.legendre.leggauss(n)
    return np.asarray((lo+hi)/2+(hi-lo)/2*g,dtype=RDT),np.asarray((hi-lo)/2*w,dtype=RDT)
def maps(ga):
    return (lambda w:D531.val(ga,w).v),(lambda w:D531.deriv(ga,w).v),(lambda w:D531.val(ga,w).d)

def chiW(f,df,vf,loc):
    """chi = [xi(u)-xi(v)] J(z) Yd(y) W(x)  (ghost -1, b0 chi != 0), pushed forward by f, and Q_B chi:
    Q chi = (X(u)-X(v)) J Yd W - Xi [ d_z V(z) Yd W - J d_y Y(y) W ];  local d by central difference."""
    u,v,z,y,x=loc; h=RDT(1e-5)
    Xi=('Xi',f(u),f(v)); Wt=[('c',f(x),'',vf(x)),('O',f(x))]; Jz=('J',f(z)); Yd=[('dx',f(y)),('m2',f(y))]
    V=lambda q:[('c',f(q),'',vf(q)),('J',f(q))]
    Y2=lambda q:[('c',f(q),'',vf(q)),('dx',f(q)),('m2',f(q))]
    chi=[(df(z)*df(y),[],[Xi,Jz]+Yd+Wt)]
    q=[(s*df(z)*df(y),[('X',f(p),vf(p))],[Jz]+Yd+Wt) for s,p in((1,u),(-1,v))]
    for s in(1,-1):
        q.append((-s/(2*h)*df(y),[],[Xi]+V(z+s*h)+Yd+Wt))
        q.append(( s/(2*h)*df(z),[],[Xi,Jz]+Y2(y+s*h)+Wt))
    return chi,q
def chiV(f,df,vf,loc):
    """chi' = [xi(u)-xi(v)] V(z) Yd(y) O(x):  Q chi' = (X(u)-X(v)) V Yd O - Xi [ V d_y Y O - V Yd d_x W ]."""
    u,v,z,y,x=loc; h=RDT(1e-5)
    Xi=('Xi',f(u),f(v)); Vt=[('c',f(z),'',vf(z)),('J',f(z))]; Yd=[('dx',f(y)),('m2',f(y))]; Ox=('O',f(x))
    Y2=lambda q:[('c',f(q),'',vf(q)),('dx',f(q)),('m2',f(q))]; W=lambda q:[('c',f(q),'',vf(q)),('O',f(q))]
    chi=[(df(y)*df(x),[],[Xi]+Vt+Yd+[Ox])]
    q=[(s*df(y)*df(x),[('X',f(p),vf(p))],Vt+Yd+[Ox]) for s,p in((1,u),(-1,v))]
    for s in(1,-1):
        q.append((-s/(2*h)*df(x),[],[Xi]+Vt+Y2(y+s*h)+[Ox]))
        q.append(( s/(2*h)*df(y),[],[Xi]+Vt+Yd+W(x+s*h)))
    return chi,q
def JO(f,df,vf,z,x): return [(df(z)*df(x),[],[('J',f(z)),('O',f(x))])]

def corr(src,X,y,vel=None,dD=None,dy=None):
    return sum(w*expand(X+[Dtok(dD),Ytok(y,dy)]+xx+[t,MU],vel) for w,xx,t in src)
def geo(t,part,word,ph,alpha=3): return G(alpha,t,part,word,ph)
def zero_form(build,t,part,word,ph,wa):
    ga,a,aD,y,p=geo(t,part,word,ph); src=build(*maps(ga)); f,_,vf=maps(ga)
    return corr(src,[('X',f(CDT(wa)),None),('X',p.v,None)],y.v)
def one_form(build,t,part,word,ph,wa):
    """normalised like D531 eq (1): minus the literal <B X X D Y A mu>"""
    ga,a,aD,y,p=geo(t,part,word,ph); src=build(*maps(ga)); f,_,vf=maps(ga)
    return -corr(src,[('X',f(CDT(wa)),vf(CDT(wa))),('X',p.v,p.d)],y.v,1,aD.d/aD.v,y.d)
def xi_join(build,t,part,word,ph,wa,pref):
    """- <[xi(p)-xi(pref)] X(a) D Y A mu>, the join that replaces X(pref) by X(p) for A=Q chi."""
    ga,a,aD,y,p=geo(t,part,word,ph); src=build(*maps(ga)); f,_,vf=maps(ga)
    return -corr(src,[[('Xi',p.v,pref)],('X',f(CDT(wa)),None)],y.v)

# ---- H: propagated, b0-stripped collar primitive
def upper_collar(nq,nl,alpha=3,rho=1/6,lo=0,hi=1,sides=(1,-1)):
    """grid of int_0^1 dlam/lam lam^L0 b0 K_v, D531 eq (3): columns (u,y,z,x,b,weight), state Xi(u,y)c_b J(z)Yd(y)O(x)."""
    q,qw=gauss(0,1,nq); l,lw=gauss(lo,hi,nl); t=RDT(1)/(2*alpha); out=[]
    q=q[:,None];qw=qw[:,None];l=l[None,:];lw=lw[None,:]
    for side in sides:
        g=lambda w:side*t+w/alpha**2/(1-side*t*w); dg=lambda w:1/RDT(alpha**2)/(1-side*t*w)**2
        x=-side*t;u=side*t
        zp,yp=g(1j*rho*q),g(-1j*rho*q); dzp,dyp=1j*rho*dg(1j*rho*q),-1j*rho*dg(-1j*rho*q)
        for z,y,dz,dy,m in((zp,yp,dzp,dyp,1),(yp,zp,dyp,dzp,-1)):
            for b,c in((x+0*z,y*dz-z*dy),(y,-x*dz),(z,x*dy)):
                out.append([np.broadcast_to(a,(nq,nl)).ravel() for a in(l*u+0j,l*y,l*z,l*x+0j,l*b,side*m*c*qw*lw*l)])
    return [np.concatenate([o[k] for o in out])[:,None] for k in range(6)]
def H_tokens(f,df,src):
    u,y,z,x,b,W=src
    return W*df(z)*df(y)*df(x)/df(b),[('Xi',f(u),f(y)),('c',f(b),'',None),('J',f(z)),('dx',f(y)),('m2',f(y)),('O',f(x))]
def circle(R,N,off=.3): return R*np.exp(2j*np.pi*(np.arange(N)+off)/N).astype(CDT) if R else np.zeros(1,dtype=CDT)
def contact0(src,t,part,word,phases,wa):
    """four-open zero form of X0 H with the inherited lower PCO mean, at propagation parameter t"""
    tot=0
    for ph in phases:
        ga,a,aD,y,p=geo(CDT(t),part,word,ph); f,df,_=maps(ga); w,st=H_tokens(f,df,src)
        v=expand([('X',f(wa[None,:]),None),('X',p.v,None),Dtok(None),Ytok(y.v,None),st,MU])
        tot=tot+np.sum(w*v)/len(wa)
    return complex(tot/len(phases))
def parent(src,wa,alpha=3):
    """three-open cubic <D(0) X0H(1) mu(inf)> on the r=0 B.1 map f(w)=1+w/[alpha(1-w/2alpha)]"""
    P,t=RDT(1)/alpha,RDT(1)/(2*alpha); f=lambda h:1+P*h/(1-t*h); df=lambda h:P/(1-t*h)**2
    w,st=H_tokens(f,df,src)
    return complex(np.sum(w*expand([('X',f(wa[None,:]),None),Dtok(None),st,MU]))/len(wa))
