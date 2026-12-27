"""Bounded-arithmetic proof of condition (H) for sound speed cap s=1 and ratio caps x' just above 1/3 (k=1/x' in [3-1e-6,3]), and of
   'every candidate star with F<=0 has C < 0.31259' at x'=1/3. Ball arithmetic: python-flint. Argument: REFEREE.md.
State of the outer layer, x=ln r: v=R V, y=R Y, z=R(1+k0 Y), R=4 pi r^2 eps_s, angle t, and L (lower bound for c).
State of the core (eps_c=1): v=R V, y=R Y, z=k y, t.
Each run carries a centre point (high-order Taylor step, remainder from a verified tube) plus componentwise radii d with
d(x+h) <= exp(h M) d, M_ii >= J_ii, M_ij >= |J_ij| on the tube (comparison lemma for Metzler systems).
usage: python3 bounded.py H [k_lo k_hi k0 L0] | C | neg | test"""
import sys, time
from flint import arb, arb_series, arb_mat, ctx
ctx.prec=80; K=9; ctx.cap=K+1
BAD=(AssertionError,ArithmeticError,ZeroDivisionError,ValueError)   # any of these fails the cell, never passes it
PI=arb.pi(); ONE=arb(1)
def ball(lo,hi): return arb(lo).union(arb(hi))
def up(a): return arb(a.abs_upper())
def pos(a): return bool(a>0)           # certain
class D:                                # value + gradient
    __slots__=('v','g')
    def __init__(s,v,g): s.v=v; s.g=g
    def __add__(a,b): return D(a.v+b.v,[p+q for p,q in zip(a.g,b.g)]) if isinstance(b,D) else D(a.v+b,a.g)
    __radd__=__add__
    def __neg__(a): return D(-a.v,[-p for p in a.g])
    def __sub__(a,b): return a+(-b)
    def __rsub__(a,b): return (-a)+b
    def __mul__(a,b): return D(a.v*b.v,[p*b.v+a.v*q for p,q in zip(a.g,b.g)]) if isinstance(b,D) else D(a.v*b,[p*b for p in a.g])
    __rmul__=__mul__
    def inv(a): i=1/a.v; j=-i*i; return D(i,[p*j for p in a.g])
    def __truediv__(a,b): return a*(b.inv() if isinstance(b,D) else 1/arb(b))
    def __rtruediv__(a,b): return a.inv()*b
    def sqrt(a): s=a.v.sqrt(); return D(s,[p/(2*s) for p in a.g])
    def sin(a): c=a.v.cos(); return D(a.v.sin(),[p*c for p in a.g])
    def cos(a): c=-a.v.sin(); return D(a.v.cos(),[p*c for p in a.g])
def parts(U,core,k):
    V,Y,t,R=U[:4]; Z=k*Y if core else 1+k*Y
    q=(1-2*R*V).sqrt(); nu=(V+Y)/q; n=R*nu; a=q+n; Pn=(2*Y-R*nu*nu)/nu; Dn=(Z-V)/nu
    return V,Y,t,R,Z,q,nu,n,a,Pn,Dn
def field(U,core,k):
    V,Y,t,R,Z,q,nu,n,a,Pn,Dn=parts(U,core,k); S,C=t.sin(),t.cos(); Nn=Pn+Dn
    r=(1+2*R*Y)*S*S+(1-2*n*n)*S*C+2*C*C
    f=[Z-3*V,-(Y+Z)*R*nu/q,(r/a-2*Nn*S*C)/q,2*R]
    if not core:
        L=U[4]; ir=1/r; rn=(4*C*C-4*n*n*S*C-2*a*a*S*S)*ir; ra=n/a*((a*a+n*n)*S*S-(1-2*n*n)*S*C-2*C*C)*ir
        f.append(((1-L*Pn)*(rn+ra)-L*(2*a-4*n-Nn+Dn*rn))/q)
    return f
def tube(c,d,h,core,k):
    B0=[a+arb(0,b) for a,b in zip(c,d)]; H=ball(0,h); B=B0
    for _ in range(12):
        F=field(B,core,k); N=[b+H*f for b,f in zip(B0,F)]
        if _ and all(b.contains(x) for b,x in zip(B,N)): return N
        B=[b+H*f*arb('1.3')+arb(0,up(h*f)*arb('0.3')+arb('1e-20')) for b,f in zip(B0,F)]
        if not all(b.is_finite() for b in B): break
    raise ArithmeticError('tube')
def step(c,d,h,core,k,B=None):
    """c: exact centre, d: radii, h>0 exact. Returns the new c,d and the tube."""
    if B is None: B=tube(c,d,h,core,k)
    m=len(c)
    def tay(u0):
        co=[[x] for x in u0]
        for j in range(K):
            ctx.cap=j+1; F=field([arb_series(q) for q in co],core,k)
            for i in range(m): co[i].append(F[i][j]/(j+1))
        ctx.cap=K+1; return co
    A=tay(c); Rm=tay(B); e=[]
    for i in range(m):
        s=Rm[i][K]
        for j in range(K-1,-1,-1): s=s*h+A[i][j]
        e.append(s)
    J=field([D(b,[ONE if i==j else arb(0) for j in range(m)]) for i,b in enumerate(B)],core,k)
    M=arb_mat(m,m,[ (arb(J[i].g[j].upper()) if i==j else up(J[i].g[j]))*h for i in range(m) for j in range(m)])
    E=M.exp(); dd=[up(sum((up(E[i,j])*d[j] for j in range(m)),arb(0))+up(e[i]-arb(e[i].mid()))) for i in range(m)]
    return [arb(x.mid()) for x in e],dd,B
def checks(B,k0,want):
    """On a box of the outer layer: r>0, z>v, n>0 and, for want='H', T1 cos^2 t>0 where P>0 and 1-L P/n>0 where P<=0."""
    V,Y,t,R,Z,q,nu,n,a,Pn,Dn=parts(B,False,k0); S,C=t.sin(),t.cos(); r=(1+2*R*Y)*S*S+(1-2*n*n)*S*C+2*C*C
    if not(pos(r) and pos(Dn) and pos(nu) and pos(q)): return False          # R>0 always, since R'=2R
    if want!='H': return True
    if not Pn<0:
        be=2*Y+R*nu*nu; b=R*be                       # T1 cos^2 t / R
        T=2*be*C*C+2*R*nu*nu*(1-b)*S*C-S*S*(a*a*be-4*a*a*R*nu*nu+2*R*nu*nu*n*n)
        if not pos(T-TM*(be+R*nu*nu)): return False
    if not Pn>0 and not pos(1-B[4]*Pn-HM): return False
    return True
def ended(B,k0):
    "certain that y<0 or t>T0 at every point of the box (t in (pi/2,3pi/2) used through T0=pi+atan K0)"
    V,Y,t,R,Z,q,nu,n,a,Pn,Dn=parts(B,False,k0); K0=(2*R*Y/n+n-2*a)/q; G=PI+K0.atan()-t
    if Y<0 or G<0: return True
    return any(Y*w+G<0 for w in(.25,.5,1,2,4,8,16,64))
TM=HM=arb(0)                            # margins; raised above the true minima as negative controls
def smallcores(k,k0,Rs,V):
    "every corner with R<=Rs starts inside the box V of the outer layer (y rises near the centre, so those corners have core R<=Rc)"
    Rc=arb((Rs*k/(k-k0)*arb('1.1')).mid()); b=centre(True,k,1/k,Rc,Rc*arb('2.5')+80*arb(k.rad()))
    assert b[1]*(k-k0)*Rc>Rs and V[0].contains(b[0]/(b[1]*(k-k0))) and V[2].contains(b[2]) and parts([*b,ball(0,Rc)],True,k)[9]<2
def outer(c,d,k0,want,h0=arb(3)/64):
    x=0.
    for it in range(400):
        B0=[a+arb(0,b) for a,b in zip(c,d)]
        if ended(B0,k0): return 'end'
        for tr in range(6):
            h=h0/2**tr
            try: B=tube(c,d,h,False,k0)
            except BAD: continue
            if checks(B,k0,want): break
        else: return None
        c,d,_=step(c,d,h,False,k0,B)
        if not all(q<2 for q in d): return None
    return None
def surface(c,d,k0,h0=arb(3)/64):
    "runs to y=0; returns balls for C and F=t-T0 there"
    for it in range(400):
        F=[a.mid() for a in field(c,False,k0)]; g=-c[1]/F[1]; last=bool(g<h0); h=arb(g.mid()) if last else h0
        if last and h<arb('1e-9'): break
        for tr in range(6):
            try: c,d,B=step(c,d,h,False,k0); break
            except BAD: h=h/2; h=arb(h.mid())
        else: return None
        if not checks(B,k0,'C'): return None
    w=arb(0,arb('1e-6'))                                   # remaining crossing: solve on a wider tube
    for tr in range(30):
        Bx=[a+arb(0,b) for a,b in zip(c,d)]; T=[b+f*w for b,f in zip(Bx,field(Bx,False,k0))]; T=[b+f*w*arb('1.1') for b,f in zip(Bx,field(T,False,k0))]
        Fv=field(T,False,k0); N=[b+f*w for b,f in zip(Bx,Fv)]
        if not all(p.contains(q) for p,q in zip(T,N)): return None
        if not Fv[1]<0: return None
        g=up(Bx[1]/Fv[1])
        if arb(w.rad())>g: break
        w=arb(0,g*2)
    else: return None
    V,Y,t,R,_=N; v=R*V; q=(1-2*v).sqrt(); K0=-(2*q+v/q)/q
    return v,t-PI-K0.atan()
def centre(core,k,Y1,Rs,e):
    """Box that contains every solution leaving the centre (core) or a corner with R<=Rs (outer) until R=Rs: the flow points inwards on its faces."""
    Vc=(k*Y1 if core else 1+k*Y1)/3; Rb=ball(0,Rs); m=3 if core else 4; mid=[Vc,Y1,PI/4]+([] if core else [arb('0.5')])
    wd=[e,e/4,25*e,120*e]; V=[a+arb(0,w) for a,w in zip(mid,wd)]
    full=lambda W:[W[0],W[1],W[2],Rb]+W[3:]
    nu=(V[0]+V[1])/(1-2*Rb*V[0]).sqrt(); Z=k*V[1]+(0 if core else 1); drop=up((V[1]+Z)*nu/(1-2*Rb*V[0]).sqrt())*Rs/2
    assert drop+up(Y1-arb(Y1.mid()))<e/4
    for i in(0,2,3)[:m-1]:
        for sg in(-1,1):
            W=list(V); W[i]=mid[i]+sg*wd[i]; f=field(full(W),core,k)[i if i<3 else 4]; assert (sg*f)<0,(i,sg,f)
    return V
def curve(k,Rs=arb('1e-9'),h=arb(1)/64):
    "verified core run; list of (x, centre, radii) until P<0 for certain"
    V=centre(True,k,1/k,Rs,Rs*40+80*arb(k.rad())); c=[arb(a.mid()) for a in V]+[arb(Rs.mid())]; d=[up(a-arb(a.mid())) for a in V]+[up(Rs-arb(Rs.mid()))]; out=[(arb(0),c,d)]; x=arb(0)
    while True:
        c,d,B=step(c,d,h,True,k); x=x+h; x=arb(x.mid()); out.append((x,c,d)); V,Y,t,R,Z,q,nu,n,a,Pn,Dn=parts([a+arb(0,b) for a,b in zip(c,d)],True,k)
        if Pn<0: return out
def corner(seg,lo,hi,k,k0,L0):
    "ball for the outer-layer start for all corners with core coordinate in seg.x+[lo,hi]"
    x,c,d=seg; m=(lo+hi)/2; w=(hi-lo)/2
    if m>0: c,d,_=step(c,d,arb(m),True,k)
    b0=[a+arb(0,e) for a,e in zip(c,d)]; W=arb(0,arb(w)); F=field(b0,True,k); T=[b+f*W*arb('1.2')+arb(0,arb('1e-22')) for b,f in zip(b0,F)]; N=[b+f*W for b,f in zip(b0,field(T,True,k))]
    assert all(p.contains(q) for p,q in zip(T,N))
    V,Y,t,R=N; Pn=parts(N,True,k)[9]; assert Pn*L0<1              # L0 <= n/P at every corner with P>0
    g=Y*(k-k0); Vo=V/g; Ro=R*g; Yo=1/(k-k0); U=[Vo,Yo,t,Ro,L0]
    return [arb(a.mid()) for a in U],[up(a-arb(a.mid())) for a in U]
def proveH(k,k0,L0,Rs=arb('0.0001'),e=arb('0.001')):
    T0=time.time(); Y1=1/(k-k0)
    V=centre(False,k0,Y1,Rs,e); full=[V[0],V[1],V[2],ball(0,Rs),V[3]]; assert checks(full,k0,'H') and L0>V[3].lower() and L0<V[3].upper()
    smallcores(k,k0,Rs,V); c=[V[0],V[1],V[2],Rs,V[3]]; d=[up(a-arb(a.mid())) for a in c]; c=[arb(a.mid()) for a in c]
    r=outer(c,d,k0,'H'); assert r,'centre box failed'
    segs=curve(k); n=bad=0; worst=1
    for i in range(len(segs)-1):
        s=segs[i]; h=1/64
        if (s[2] and (segs[i+1][1][3]*segs[i+1][1][1]*(k-k0)+arb('1e-9')*10)<Rs): continue    # corner radius below Rs: done by the centre box
        S=[(0.,h)]
        while S:
            lo,hi=S.pop(); ok=False
            try: ok=outer(*corner(s,lo,hi,k,k0,L0),k0,'H')
            except BAD: ok=False
            if ok: n+=1; worst=min(worst,hi-lo)
            elif hi-lo<1e-5: bad+=1; print('FAILED at',float(s[0].mid())+lo)
            else: m=(lo+hi)/2; S+=[(m,hi),(lo,m)]
    print('(H): k=1/x in',k.str(12),'k0',k0.str(6),'| centre box ok, corner cells proved',n,'failed',bad,'| smallest cell %.2g'%worst,'| %.0f s'%(time.time()-T0),flush=True); return bad==0
def proveC(k,k0,Cmax):
    T0=time.time(); segs=curve(k); n=bad=0; lab=[0,0]; Rs=arb('1e-4'); V=centre(False,k0,1/(k-k0),Rs,arb('0.001')); smallcores(k,k0,Rs,V); c=[V[0],V[1],V[2],Rs,V[3]]
    r=surface([arb(a.mid()) for a in c],[up(a-arb(a.mid())) for a in c],k0); print('  smallest cores and the linear star at p1: C',r[0].str(6),'F',r[1].str(6)); assert r[0]<Cmax
    for i in range(len(segs)-1):
        s=segs[i]; h=1/64
        if segs[i+1][1][3]*segs[i+1][1][1]*(k-k0)+arb('1e-8')<Rs: continue
        S=[(0.,h)]
        while S:
            lo,hi=S.pop(); res=None
            try: res=surface(*corner(s,lo,hi,k,k0,arb('0.5')),k0)
            except BAD: pass
            if res and res[0]<Cmax: n+=1; lab[0]+=1
            elif res and res[1]>0: n+=1; lab[1]+=1
            elif hi-lo<1e-8:
                bad+=1; print('FAILED',float(s[0].mid())+lo,res)
            else: m=(lo+hi)/2; S+=[(m,hi),(lo,m)]
    print('sup C over F<=0 is below',Cmax.str(8),'| cells',n,'(C small: %d, F>0: %d)'%tuple(lab),'failed',bad,'| %.0f s'%(time.time()-T0),flush=True)
if __name__=='__main__':
    m=sys.argv[1]
    if m=='H':
        k=ball(sys.argv[2],sys.argv[3]) if len(sys.argv)>3 else ball('2.999999','3'); k0=arb(sys.argv[4]) if len(sys.argv)>4 else ONE; L0=arb(sys.argv[5]) if len(sys.argv)>5 else arb('0.5')
        proveH(k,k0,L0)
    if m=='C': proveC(arb(3),ONE,arb('0.31259'))
    if m=='neg':                                                  # each must fail: margin raised past the true minimum
        k=arb(3); segs=curve(k)
        for name,tm,hm in(('true conditions',0,0),('T1/(b+n^2)>0.30 (true minimum 0.381)','0.30',0),('T1/(b+n^2)>0.42','0.42',0),('1-L P/n>0.55 (true minimum 0.640)',0,'0.55'),('1-L P/n>0.70',0,'0.70')):
            TM,HM=arb(tm),arb(hm); r=[]
            for i in range(560,len(segs)-1,3):
                try: r.append(outer(*corner(segs[i],0.,1/512,k,ONE,arb('0.5')),ONE,'H') is not None)
                except Exception: r.append(False)
            print('%-42s cells passed %d of %d'%(name,sum(r),len(r)),flush=True)
    if m=='test':                                                 # do the balls contain ordinary high-accuracy numerics?
        import numpy as np; from scipy.integrate import solve_ivp; from explore import core; from explore2 import g as rhs; rng=np.random.default_rng(0); co=core(1.,1/3); bad=tot=0; big=0
        segs=curve(arb(3)); z0=1e-7
        for i in rng.integers(560,len(segs)-4,12):
            s=segs[i]; Y,R=float(s[1][1].mid()),float(s[1][3].mid()); lo=1/256; w=1/2048; u=rng.uniform(-w,w)
            X=np.log(float(s[1][3].mid()))/2+lo+u; v,y,t=co.sol(X)[:3]; c,d=corner(s,lo-w,lo+w,arb(3),ONE,arb('0.5')); U=np.array([v,y,t,2*y,.5]); x=0
            for n in range(75):
                U=solve_ivp(rhs,(0,1/64),U,args=(1.,),rtol=1e-12,atol=1e-15,method='DOP853').y[:,-1]; c,d,_=step(c,d,arb(1)/64,False,ONE); v,y,t,r,L=U
                for p,a,b in zip((v/r,y/r,t,r,L),c,d): e=abs(p-float(a.mid())); f=float(b.mid())+float(b.rad()); tot+=1; bad+=e>f+1e-9; big=max(big,f)
                if y<0: break
        print('containment test: %d comparisons, %d outside, largest radius %.3g'%(tot,bad,big))
