"""The sewn cell  X0 b0/L0 (1-P0) S_up  x  lower four-open disk, evaluated as a BOUNDARY integral of beta.
Since Omega = +- d beta with Omega(ref)=0, the 3-d cell equals the 2-d integral of beta over its seam lambda=1
(chain C of the upper disk x lower chart) plus massless necks.  Float arithmetic, no reuse of D531 kernels."""
import numpy as np, sys
from numpy.polynomial.legendre import leggauss
al=3.; tA=1/(2*al)
def dt(M): return np.linalg.det(M)
KC=[('Z',0),('B',0),('X',0),('D',0),('D',1),('Y',0),('R',0)]
def ghost(P,vels,Xs,cols):
    """det with PCO rows and their derivatives; returns dict of derivative orders"""
    sh=np.broadcast(*P.values(),*Xs).shape
    def row_v(v): return [np.broadcast_to(v['L'] if d else v[k],sh) for k,d in cols]
    def row_x(a,o):
        r=[]
        for k,d in cols:
            n=1+d+o; f=(-1)**o*[1,1,2,6][n-1] if o else 1
            # d/da of 1/(a-P)^(1+d)
            r.append(np.broadcast_to(1/(a-P[k])**(1+d) if o==0 else -(1+d)/(a-P[k])**(2+d),sh))
        return r
    def row_z(n): return [np.broadcast_to((n*P[k]**(n-1) if n else 0*P[k]) if d else P[k]**n,sh) for k,d in cols]
    import itertools
    out={}
    for os in itertools.product((0,1),repeat=len(Xs)):
        M=[row_v(v) for v in vels]+[row_x(a,o) for a,o in zip(Xs,os)]+[row_z(n) for n in range(3)]
        out[os]=dt(np.moveaxis(np.array(M,dtype=complex),(0,1),(-2,-1)))
    return out
def K7(P,vels,to,fr,a,p):
    C=ghost(P,vels,[a,p],KC)
    def er(h,o): return [(-2)**o*1/(h-P['B'])**(2+o),(-2)**o/(h-P['Y'])**(2+o),(-1)**o*(1/(h-to)**(1+o)-1/(h-fr)**(1+o))]
    sh=C[0,0].shape
    def E(i,j): return dt(np.moveaxis(np.array([[np.broadcast_to(x,sh) for x in er(h,o)] for h,o in ((P['D'],0),(a,i),(p,j))],dtype=complex),(0,1),(-2,-1)))
    def F(b): return (b-P['Z'])*(b-P['X'])**2*(b-P['B'])**4*(b-P['Y'])**4*(b-P['R'])
    def dl(b): return 1/(b-P['Z'])+2/(b-P['X'])+4/(b-P['B'])+4/(b-P['Y'])+1/(b-P['R'])
    G=F(a)*F(p)/(a-p)**4; la=dl(a)-4/(a-p); lp=dl(p)-4/(p-a); lap=-4/(a-p)**2
    # (d_a+2d_A)(d_p+2d_Q) [C(a,p) E(A,Q) G(a,p)]
    E0,Ea,Ep,Eap=E(0,0),E(1,0),E(0,1),E(1,1); c0,ca,cp,cap=C[0,0],C[1,0],C[0,1],C[1,1]
    Cg=c0; Da=ca+c0*la; Dp=cp+c0*lp; Dap=cap+ca*lp+cp*la+c0*(la*lp+lap)
    T=(Dap*E0+2*Dp*Ea+2*Da*Ep+4*Cg*Eap)*G/16
    z,b,x,y,r=[P[k] for k in 'ZBXYR']
    return T/((z-x)*(z-b)*(z-y)*(z-r)*(x-b)**2*(x-y)**2*(x-r)*(b-y)**4*(b-r)*(y-r))
K6c=[c for c in KC if c[0]!='B']; K5c=[c for c in K6c if c[0]!='Y']
def K5(P,vels,to,fr,a):
    """closed Ybar already attached (1/4); move p -> Y, X0 at a in +2 branch"""
    C=ghost(P,vels,[a],K6c)
    def er(h,o): return [(-2)**o/(h-P['Y'])**(2+o),(-1)**o*(1/(h-to)**(1+o)-1/(h-fr)**(1+o))]
    e=lambda o:(lambda u,v:u[0]*v[1]-u[1]*v[0])(er(P['D'],0),er(a,o))
    F=(a-P['Z'])*(a-P['X'])**2*(a-P['Y'])**4*(a-P['R']); l=1/(a-P['Z'])+2/(a-P['X'])+4/(a-P['Y'])+1/(a-P['R'])
    z,x,y,r=[P[k] for k in 'ZXYR']
    return -(((C[1,]+C[0,]*l)*e(0)+2*C[0,]*e(1))*F)/4/((z-x)*(z-y)*(z-r)*(x-y)**2*(x-r)*(y-r))
def K3(P,vels,to,fr):
    C=ghost(P,vels,[],K5c)[()]; z,x,r=P['Z'],P['X'],P['R']
    return C*(1/(P['D']-to)-1/(P['D']-fr))/((z-x)*(z-r)*(x-r))
KAP=0.137+0.291j
X0PTS=[0.]   # X0 points in the node frame; set by circle(radius,n)
def circle(r,n):
    X0PTS[:]=[r*np.exp(2j*np.pi*(k+.31)/n) for k in range(n)]
def lower(part,v):
    """frame mu=oo: returns t-data, map A as matrix, PCO list. All functions of v only (float/array)."""
    r0=1/(4*al*al);t0=4*r0/(1+r0)**2;CR=(1+r0)/(al*(1-r0));de=1/(al*(4*al*al-1))
    if part=='C':
        t=v;s=de*(1-2*t)/(1-2*t0); b0=CR/2+s;b1=CR*(2*t-1)/2-s;b2=-CR/2+s
        return 0*t,t,CR*t,CR*t*(1-t),(CR*(1-t)+b2,1+0*t,b2,1+0*t),[-1+0*t,2-t,2*t/(1+t),t/2]
    r=v;tl=4*r/(1+r)**2;T=lambda u:1-(1-r)/((1+r)*u);TG=lambda u:4*r/((1+r)*(r*u-u+r+1))
    k=(1-r)/(1+r)
    TM=(1+0*r,-k,1+0*r,0*r);TGM=(0*r,4*r,(1+r)*(r-1),(1+r)**2);f1=(2,0,1,2*al);f2=(1,2*al,-1,2*al);f3=(1,-2*al,2,0)
    mm=lambda g,h:(g[0]*h[0]+g[1]*h[2],g[0]*h[1]+g[1]*h[3],g[2]*h[0]+g[3]*h[2],g[2]*h[1]+g[3]*h[3])
    leg=[mm(TGM,f3),mm(TGM,f1),mm(TM,f3),mm(TM,f1)]
    rad=lambda g:(g[0]*g[3]-g[1]*g[2])/g[3]**2
    if part=='L': return 0*r,tl,rad(leg[0]),rad(leg[1]),leg[2],[TG(-1.),TG(.5),TG(2.)]
    MR=(1+0*r,-tl,1+0*r,0*r); L2=[mm(MR,leg[j]) for j in (1,2,3)]; X=mm(MR,mm(TM,f2)); n=32
    w=[(1+4*al*al*r)/2*np.exp(2j*np.pi*(j+.37)/n) for j in range(n)]
    return 0*r,1-tl,rad(L2[0]),rad(L2[1]),L2[2],[(X[0]*q+X[1])/(X[2]*q+X[3]) for q in w]
def conf(part,v,word,zl,bl,xl,ul,lam=1.):
    """absolute positions in the finite frame, log a_D, PCOs (u, a, p list)"""
    p0,pt,a0,a1,A,ps=lower(part,v); f=lambda w:(A[0]*w+A[1])/(A[2]*w+A[3])
    D,Y,aD=(p0,pt,a0) if word==1 else (pt,p0,a1)
    g=lambda z:z/(1+KAP*z)
    P=dict(Z=g(f(lam*zl)),B=g(f(lam*bl)),X=g(f(lam*xl)),D=g(D),Y=g(Y))
    return P,np.log(aD+0j)-2*np.log(1+KAP*D),g(f(lam*ul)),[g(f(lam*c)) for c in X0PTS],[g(p) for p in ps]
def form(part,v,word,S,dirs,lam=1.,attached=True):
    """beta contracted with two directions. S=(z,b,x,u) local; dirs: each (dv, dz,db,dx, dlam)"""
    h=2e-4; vel=[]
    sh=np.broadcast(v,S[0],lam)
    P,lg,u,a,ps=conf(part,v,word,*S,lam); P={k:np.broadcast_to(x,sh.shape).astype(complex) for k,x in P.items()}; P['R']=np.full(sh.shape,1/KAP)
    for d in dirs:
        def at(e):
            Q,l,_,_,_=conf(part,v+e*d[0],word,S[0]+e*d[1],S[1]+e*d[2],S[2]+e*d[3],S[3],lam+e*d[4]); return Q,l
        q=[at(e) for e in (h,-h,2*h,-2*h)]
        der=lambda F:(8*(F(q[0])-F(q[1]))-(F(q[2])-F(q[3])))/(12*h)
        w={k:np.broadcast_to(der(lambda t:t[0][k]),sh.shape) for k in 'ZBXDY'}; w['R']=np.zeros(sh.shape); w['L']=np.broadcast_to(der(lambda t:t[1]),sh.shape); vel.append(w)
    tot=0
    for a1 in a:
        tot=tot-.0625*K3(P,vel,P['X'],a1)/len(a)
        for p in ps:
            t=-.25*K5(P,vel,P['Y'],p,a1)
            if not attached: t=t+K7(P,vel,P['B'],u,a1,p)
            tot=tot+t/len(ps)/len(a)
    return tot
def gl(lo,hi,n):
    g,w=leggauss(n);return (lo+hi)/2+(hi-lo)/2*g,(hi-lo)/2*w
def chain(n,R=.4,rho=1/6):
    """oriented upper chain: list of (z,b,x,u, dz,db,dx, weight, attached)"""
    out=[]
    gz=lambda s,w:s*tA+w/(al**2*(1-s*tA*w)); dg=lambda s,w:1/(al**2*(1-s*tA*w)**2)
    q,w=gl(0,1,n)
    for s in (1,-1):
        for m in (1,-1):
            a,b=1j*rho*m,-1j*rho*m
            out.append((gz(s,a*q),gz(s,b*q),-s*tA+0*q,s*tA+0*q,a*dg(s,a*q),b*dg(s,b*q),0*q,s*m*w,False))
    ze=gz(1,1j*rho)+tA; r0,th0=abs(ze),np.angle(ze)
    # fill: log-spiral from collar end to iR at x=-t, jump in x, mirror image to the other collar
    u,wu=gl(0,1,n); rr=np.exp(np.log(r0)*(1-u)+np.log(R)*u); th=th0+(np.pi/2-th0)*u; z1=rr*np.exp(1j*th); dz1=z1*(np.log(R/r0)+1j*(np.pi/2-th0))
    zz=0*u
    for cj in (1,-1):
        c=(lambda x:x) if cj==1 else np.conj
        out.append((c(z1)-tA,zz+5,zz-tA,zz+tA,c(dz1),zz,zz,cj*wu,True))
        out.append((c(-np.conj(z1))+tA,zz+5,zz+tA,zz-tA,c(-np.conj(dz1)),zz,zz,-cj*wu,True))
        x=-tA+2*tA*u; out.append((c(1j*R)+x,zz+5,x,zz,2*tA+zz,zz,2*tA+zz,cj*wu,True))
    return out
def seam(word,n,nt,R=.4,rho=1/6,parts='LCR',sub=True,neck=0.):
    """int over chain x lower chart at lambda=1. Left pole removed with coefficient fitted-free: returned separately."""
    r0=1/(4*al*al);t0=4*r0/(1+r0)**2; res={}
    for name,lo,hi,sg in (('L',0,r0,1),('C',t0,1-t0,1),('R',0,r0,-1)):
        v,wv=gl(lo,hi,nt); tc=tf=0
        for z,b,x,u,dz,db,dx,w,att in chain(n,R,rho):
            S=[k[:,None] for k in (z,b,x,u)]; V=v[None,:]
            d1=(0,dz[:,None],db[:,None],dx[:,None],0); d2=(np.maximum(1e-9,1.)*0+1,0,0,0,0)
            if name!='C': # differentiate in log r for accuracy
                d2=(V,0,0,0,0); f=form(name,V,word,S,(d1,d2),attached=att)/V
            else: f=form(name,V,word,S,(d1,d2),attached=att)
            if name=='L' and sub:
                e=1e-4*r0*np.ones((1,1)); pole=form(name,e,word,S,(d1,(e,0,0,0,0)),attached=att)
                e2=e/2; p2=form(name,e2,word,S,(d1,(e2,0,0,0,0)),attached=att); pole=2*p2-pole
                f=f-pole/V; res['pole_'+('fill' if att else 'collar')]=res.get('pole_'+('fill' if att else 'collar'),0)+np.sum(w[:,None]*pole)
            val=np.sum(w[:,None]*wv[None,:]*f)*sg
            if att: tf+=val
            else: tc+=val
        res[name]=(tf,tc)
    res['fill']=sum(res[k][0] for k in 'LCR'); res['collar']=sum(res[k][1] for k in 'LCR')
    return res
def fixtures():
    import mpmath as m; from beta import beta,OFF
    rng=np.random.default_rng(3); rc=lambda:complex(*rng.normal(size=2))
    for t in range(3):
        P={k:rc()+i for i,k in enumerate('ZBXDYR')}; v=[{**{k:rc() for k in P},'L':rc()} for _ in (0,1)]; u,a,p=rc(),rc(),rc()
        mp=lambda d:{k:m.mpc(x) for k,x in d.items()}
        A={k:np.array(x) for k,x in P.items()}
        s7=K7(A,v,P['B'],u,a,p); s5=K5(A,v,P['Y'],p,a); s3=K3(A,v,P['X'],a)
        from beta import kernel
        b7=complex(kernel(mp(P),[mp(w) for w in v],m.mpc(P['B']),m.mpc(u),m.mpc(a),m.mpc(p)))
        b5=complex(kernel(mp(P),[mp(w) for w in v],m.mpc(P['Y']),m.mpc(p),m.mpc(P['B'])+OFF,m.mpc(a)))
        b3=complex(kernel(mp(P),[mp(w) for w in v],m.mpc(P['X']),m.mpc(a),m.mpc(P['B'])+OFF,m.mpc(P['Y'])+2*OFF))
        print('ratios to exact: K7',np.round(complex(b7/s7),9),' K5',np.round(complex(b5/s5),9),' K3',np.round(complex(b3/s3),9))
if __name__=='__main__':
    fixtures()
    for n,nt in ((10,14),(16,24)):
        for word in (1,2):
            r=seam(word,n,nt); print(n,nt,'word',word,{k:(np.round(v,10) if not isinstance(v,tuple) else tuple(np.round(v,10))) for k,v in r.items()},flush=True)
