"""check_blind_rwall.py  (blind Ramond wall, D392)   Claude Opus 5.6, 1 January 2027
L = lambda-tilde.  Explicit bosonised correlators; no supersymmetry total and no cutoff cancellation is used.
Torus part: even R spin structure, doubled annulus w ~ w+2pi ~ w+2 pi i t.  Disc part: doubled plane, free spin-field Wick rule.
"""
import numpy as np, cmath, math, itertools
from itertools import product
import sympy as sp
pi=math.pi
def torus_part():

    import cmath, math
    from itertools import product
    pi=math.pi
    ST=[(1,-2),(-8,-1),(8,1),(-1,2)]  # /12h
    H=1e-3
    class Tor:
        def __init__(s,t,nu):
            s.t=t; s.q=q=math.exp(-pi*t); s.nu=nu
            v=q*q; e=v**(1/24)
            for n in range(1,60): e*=1-v**n
            s.eta=e; s.c1={}; s.cn={}; s.th0=s.th(0)
            s.N=max(4,int(math.sqrt(40/(pi*t)))+3)
        def t1(s,w):
            w=complex(w); r=s.c1.get(w)
            if r is None:
                N=max(4,int(math.sqrt(40/(pi*s.t)))+4)
                r=2*sum((-1)**n*s.q**((n+.5)**2)*cmath.sin((2*n+1)*w/2) for n in range(N)); s.c1[w]=r
            return r
        def th(s,w):
            w=complex(w); r=s.cn.get(w)
            if r is None:
                N=max(4,int(math.sqrt(40/(pi*s.t)))+4)
                if s.nu==2: r=2*sum(s.q**((n+.5)**2)*cmath.cos((2*n+1)*w/2) for n in range(N))
                elif s.nu==3: r=1+2*sum(s.q**(n*n)*cmath.cos(n*w) for n in range(1,N+1))
                elif s.nu==4: r=1+2*sum((-1)**n*s.q**(n*n)*cmath.cos(n*w) for n in range(1,N+1))
                s.cn[w]=r
            return r
        def E(s,w): return s.t1(w)/s.eta**3
        def bc(s,z,w):
            n=len(z)
            if n!=len(w) or n==0: return 0
            r=s.t1(sum(z)-sum(w))/s.eta
            for i in range(n):
                for j in range(i+1,n): r*=s.E(z[i]-z[j])*s.E(w[i]-w[j])
            for a in z:
                for b in w: r/=s.E(a-b)
            return r
        def xe(s,x,y,ph):
            if len(x)!=len(y)+1 or sum(q for q,_ in ph)!=0: return 0
            S=sum(x)-sum(y)+sum(q*z for q,z in ph); r=s.eta
            for a in y: r*=s.th(S-a)
            for a in x: r/=s.th(S-a)
            for L in (x,y):
                for i in range(len(L)):
                    for j in range(i+1,len(L)): r*=s.E(L[i]-L[j])
            for a in x:
                for b in y: r/=s.E(a-b)
            for i in range(len(ph)):
                for j in range(i+1,len(ph)): r*=s.E(ph[i][1]-ph[j][1])**(-ph[i][0]*ph[j][0])
            return r
        def S(s,w): return s.th(w)/(s.th0*s.E(w))
        def psi(s,ps,trM):
            base=(s.th0/s.eta)**5; lab=[l for l,_ in ps]; z=[a for _,a in ps]
            if not ps: return base
            if len(ps)==2:
                return base*s.S(z[0]-z[1])*(trM if lab[0]=='m' else 10) if lab[0]==lab[1] else 0
            if len(ps)==4 and lab[0]==lab[1]!=lab[2]==lab[3]:
                return base*trM*(10*s.S(z[0]-z[1])*s.S(z[2]-z[3])-s.S(z[0]-z[2])*s.S(z[1]-z[3])+s.S(z[0]-z[3])*s.S(z[1]-z[2]))
            if len(ps)%2: return 0
            raise ValueError(lab)
        def JJ(s,w):
            f=s.t1; h=H
            d1=(f(w-2*h)-8*f(w-h)+8*f(w+h)-f(w+2*h))/(12*h)
            d2=(-f(w-2*h)+16*f(w-h)-30*f(w)+16*f(w+h)-f(w+2*h))/(12*h*h)
            return -(d2/f(w)-(d1/f(w))**2)
        def X(s,J):
            b=s.eta**-10
            return b if not J else (b*s.JJ(J[0]-J[1]) if len(J)==2 else 0)
        def corr(s,ops,trM):
            grp={'b':0,'c':1,'xi':2,'eta':3,'phi':4,'psi':5,'J':6}
            L=[(grp[o[0]],0 if o[0]=='J' else (abs(o[1])%2 if o[0]=='phi' else 1),o) for o in ops]
            sg=1
            for i in range(len(L)):
                for j in range(len(L)-1-i):
                    if L[j][0]>L[j+1][0]:
                        if L[j][1] and L[j+1][1]: sg=-sg
                        L[j],L[j+1]=L[j+1],L[j]
            g=[[l[2] for l in L if l[0]==k] for k in range(7)]
            if len(g[0])!=len(g[1]) or not g[0] or len(g[2])!=len(g[3])+1 or sum(o[1] for o in g[4]) or len(g[6])%2 or len(g[5])%2: return 0
            return sg*s.bc([o[1] for o in g[0]],[o[1] for o in g[1]])*s.xe([o[1] for o in g[2]],[o[1] for o in g[3]],[(o[1],o[2]) for o in g[4]])*s.psi([(o[1],o[2]) for o in g[5]],trM)*s.X([o[1] for o in g[6]])
    def der(opf,z): return [(c/(12*H),opf(z+k*H)) for c,k in ST]
    def X3(p):
        return [(c,[('b',p)]+o+[('phi',2,p)]) for c,o in der(lambda z:[('eta',z)],p)]+der(lambda z:[('b',z),('eta',z),('phi',2,z)],p)
    def Xop(p,lab):
        return X3(p)+[(c,[('c',p)]+o) for c,o in der(lambda z:[('xi',z)],p)]+[(1,[('phi',1,p),('psi',lab,p),('J',p)])]
    def V(u,ghost):
        cc=[('c',u),('c',-u)]
        r=[(1,cc+[('phi',-1,u),('psi','m',u),('phi',-1,-u),('psi','m',-u)])]
        if ghost:
            for c,o in der(lambda z:[('xi',z)],u): r.append((-c,cc+[('phi',-2,u)]+o+[('eta',-u)]))
            for c,o in der(lambda z:[('xi',z)],-u): r.append((c,cc+[('eta',u),('phi',-2,-u)]+o))
        return r
    def C(T,factors,trM):
        tot=0
        for combo in product(*factors):
            c=1;ops=[]
            for a,o in combo: c*=a; ops=ops+o
            tot+=c*T.corr(ops,trM)
        return tot
    def one(*o): return [(1,list(o))]
    def Bt(y,n): return [(2*pi/n,[('b',-pi+2*pi*k/n+1j*y)]) for k in range(n)]
    def Bu(u,r,n):
        return [(s*r*cmath.exp(2j*pi*k/n)/n,[('b',c0+r*cmath.exp(2j*pi*k/n))]) for c0,s in ((u,1),(-u,-1)) for k in range(n)]

    T=Tor(6.0,2)  # v = e^{-37}
    x0=.55-.7j
    def Kcal(u):
        # classical J: J_r J_r -> JJcl ; psi_r(P1) psi_r(P2) with M traceless (only the two cross contractions)
        P1=u+1e-4; P2=-u+1.3e-4
        tot=0
        for c,B in [(a*b,o+p) for a,o in Bt(8.,12) for b,p in Bu(u,.05,12)]:
            ops=[('xi',x0)]+B+[('phi',1,P1),('psi','r',P1),('phi',1,P2),('psi','r',P2),('c',u),('c',-u),('phi',-1,u),('psi','m',u),('phi',-1,-u),('psi','m',-u)]
            # get sign and ghosts with psi factor replaced: use trM trick: corr linear in pairings
            Td=T; old=T.psi
            T.psi=lambda ps,tr: (T.th0/T.eta)**5*(-T.S(ps[0][1]-ps[2][1])*T.S(ps[1][1]-ps[3][1])+T.S(ps[0][1]-ps[3][1])*T.S(ps[1][1]-ps[2][1]))
            tot+=c*T.corr(ops,1); T.psi=old
        return tot
    def W1(u,rem,ghost,trM,strip,eps=.03,n=8,coord='D'):
        """rem=+1: X stays at u, xi moves from -u ; rem=-1: X stays at -u, xi moves from u. returns (O1u,O1t)"""
        def circ(c0,s):
            # circle in D coordinate about u (s=+1) or its image (s=-1); w=-wbar image
            out=[]
            for k in range(n):
                D=eps*cmath.exp(2j*pi*(k+.5)/n)
                d=D
                if coord=='D':   # D = exact Moebius normalised to D = delta + O(delta^2): zeta=e^{iw}
                    # D=(z-z0)/(z-zb) * (2 i sin u)/(i z0) ; solve
                    uu=c0; z0=cmath.exp(1j*uu); zb=1/z0; kf=(z0-zb)/(1j*z0)
                    y=D/kf; z=(z0-y*zb)/(1-y); d=cmath.log(z/z0)/1j
                out.append((1/n,c0+d))
            return out
        stay=circ(rem*u,1); mov=circ(-rem*u,1)
        Xs=[(a*c,o) for a,p in stay for c,o in X3(p)]
        D=[(a,[('xi',p)]) for a,p in mov]+[(-1,[('xi',strip)])]
        r=[]
        for B in (Bu(u,.12,8),Bt(8.,4)):
            r.append(C(T,[one(('xi',x0)),B,D,Xs,V(u,ghost)],trM))
        return r

    def closure(nu=2,t0=.45,nb=40):
        u0=.9;a=.3+.5j;b=-1.1+.8j;P=2.0-.45j;yB=1.55;r=.3
        O2=lambda pa:C(Tor(t0,nu),[one(('xi',x0)),Bt(yB,nb),Bu(u0,r,nb//2),Xop(pa,'r'),Xop(P,'r'),V(u0,False)],1)
        D=[(1,[('xi',a)]),(-1,[('xi',b)])]
        O1=lambda B,t,u:C(Tor(t,nu),[one(('xi',x0)),B,D,X3(P),V(u,False)],1)
        h=1e-3; d=lambda f:(f(-2)-8*f(-1)+8*f(1)-f(2))/(12*h)
        L=O2(a)-O2(b); R=d(lambda q:O1(Bu(u0,r,nb//2),t0+q*h,u0))-d(lambda q:O1(Bt(yB,nb),t0,u0+q*h))
        return L/R
    g=closure(); print('1. closure: [Omega2(a)-Omega2(b)]/(d_t Om1_u - d_u Om1_t) =',g); assert abs(g+1)<1e-5
    K=Kcal(.9); print('2. traceless metric response of R chain, K =',K.real,'= 64 pi'); assert abs(K-64*pi)<1e-6
    # S = Nhat * int dt du O2, with Nhat*(-2 L0)(64 pi)(pi) = 2 sqrt2 pi * 8 pi L0
    Nhat=-2*math.sqrt(2)*pi*8*pi/(2*64*pi*pi); print('   Nhat =',Nhat,'= -1/(4 sqrt2)'); assert abs(Nhat+1/(4*math.sqrt(2)))<1e-12
    def coeffs(ghost,trM,norm,coord='D',rem=1):
        """integrand S_wall(u) = alpha + beta cot^2 u ; 2 pi t* = 2 ln(alpha L sin u), t*' = cot u/pi"""
        out=[]
        for u in (.6,1.3):
            o=W1(u,rem,ghost,trM,.3+14j,eps=.05,n=5,coord=coord); ct=math.cos(u)/math.sin(u)
            out.append((ct*ct,(Nhat*norm*(o[0]+ct/pi*o[1])).real))
        be=(out[0][1]-out[1][1])/(out[0][0]-out[1][0]); return out[0][1]-be*out[0][0],be
    W={}
    for nm,a in (('(i)',(False,8,1/math.sqrt(8))),('(ii)',(True,10,1/math.sqrt(8)))):
        for rem in (1,-1):
            al,be=coeffs(*a,rem=rem); W[nm,rem]=(2*be,(al-be)*pi)     # int cot^2 = 2L - pi, int 1 = pi
            print('3. wall',nm,'changer kept on side',rem,': %.4f L %+.4f pi'%(2*be,al-be))
    al,be=coeffs(True,10,1/math.sqrt(8),coord='w'); print('   wall (ii) with circle flat in w instead of D: %.4f L %+.4f pi'%(2*be,al-be))
    for rem in (1,-1):
        assert abs(W['(i)',rem][0]-16)<1e-3 and abs(W['(i)',rem][1]+8*pi)<1e-2
        assert abs(W['(ii)',rem][0]-24)<1e-3 and abs(W['(ii)',rem][1]+8*pi)<1e-2

    return W
def axion_part():
    rng=np.random.default_rng(1)
    X=np.array([[0,1],[1,0]],float);Z=np.diag([1.,-1]);e=np.array([[0,1],[-1,0]],float);I2=np.eye(2)
    def kr(*a):
        r=np.eye(1)
        for x in a:r=np.kron(r,x)
        return r
    # 8 real antisym? build SO(9) symmetric real 16x16 gammas
    Y=np.array([[0,-1j],[1j,0]])
    P={'I':I2,'X':X,'Y':Y,'Z':Z}
    names=[''.join(s) for s in itertools.product('IXYZ',repeat=4) if s.count('Y')%2==0]
    mats={n:np.real(kr(*[P[c] for c in n])) for n in names if n!='IIII'}
    # find 9 mutually anticommuting
    def grow(cur,cands):
        if len(cur)==9: return cur
        for i,n in enumerate(cands):
            r=grow(cur+[n],[m for m in cands[i+1:] if np.allclose(mats[m]@mats[n]+mats[n]@mats[m],0)])
            if r: return r
        return None
    g9=[mats[n] for n in grow([],list(mats))]
    up=np.array([g.astype(complex) for g in g9]+[1j*np.eye(16)]); lo=np.array([g.astype(complex) for g in g9]+[-1j*np.eye(16)])
    for m in range(10):
        for n in range(10): assert np.allclose(up[m]@lo[n]+up[n]@lo[m],2*(m==n)*np.eye(16))
    def null(): 
        a=rng.normal(size=10)+1j*rng.normal(size=10); b=a[:9]; a[9]=np.sqrt(-np.sum(b*b)+0j); return a
    def sl(v,g): return np.tensordot(v,g,1)
    k=null(); p=null()
    pk=np.sum(p*k)
    lam=sl(k,up)@rng.normal(size=16)   # lower-kslash kills: lambda^beta with (kslash)_{ab}lam^b=0
    assert np.allclose(sl(k,lo)@lam,0)
    f=sl(p,lo)
    def four(z1,z2,z3,z4):
        G=np.einsum
        A=G('mab,mcd->abcd',up,up)/(2*(z1-z2)*(z2-z3)*(z2-z4)*(z3-z4))
        B=G('mac,mbd->abcd',up,up)/(2*(z1-z3)*(z3-z2)*(z3-z4)*(z2-z4))
        C=G('mad,mbc->abcd',up,up)/(2*(z1-z4)*(z4-z2)*(z4-z3)*(z2-z3))
        return -A+B-C
    S2=np.einsum('rab,mbc->rmac',up,lo); sig=(S2-np.swapaxes(S2,0,1))/2   # (gamma^{rm})^a_c
    ksig=np.einsum('r,rmac->mac',k,sig)
    u=np.einsum('mab,b->ma',lo,lam)      # u_{mu a}
    def M(y,x,side):
        zi=1j;zs=side*1j*y   # psi/current side; spin of lambda at -zs
        T=four(1j,-1j,-zs,x)
        K=p*(1/(zs-1j)-1/(zs+1j))*side   # image: J of momentum for antiholomorphic side flips sign
        v=np.einsum('abcd,ab,c->d',T,f,np.einsum('m,ma->a',K,u))
        # current k_r psi^r psi^mu(zs): action -1/2 gamma^{r mu} on each spin field
        kk=side
        for idx,z in ((0,1j),(1,-1j),(2,-zs),(3,x)):
            c=-0.5/(zs-z)*kk
            if idx==0: v=v+c*np.einsum('mac,cbef,ab,me->f',ksig,T,f,u)
            if idx==1: v=v+c*np.einsum('mbc,acef,ab,me->f',ksig,T,f,u)
            if idx==2: v=v+c*np.einsum('mec,abcf,ab,me->f',ksig,T,f,u)
            if idx==3: v=v+c*np.einsum('mfc,abec,ab,me->f',ksig,T,f,u)
        return v
    def Fx(y,side,n=64):
        th=(np.arange(n)+.5)*np.pi/n
        # x = y^(1/2) cot-like
        s=np.sqrt(y); tot=0
        for t in th:
            x=s*np.tan(t-np.pi/2); w=s*(1+np.tan(t-np.pi/2)**2)*np.pi/n
            tot=tot+w*M(y,x,side)
        return tot*(1-y*y)
    y=.5; a=Fx(y,1)/lam/pk; t=(2-y+2*y*y)/(y-y**3); print('4. <axion,lambda,theta>: x-integrated /(16 pi i) =',(a[0]/(16j*pi)).real,' (2-y+2y^2)/(y-y^3) =',t); assert np.max(abs(a/(16j*pi)-t))<1e-9
    # <axion,axion> with the same four-spinor function: proportional to (1+y^2)/(y(1-y^2))
    z=[(1-yy*yy)*np.einsum('abcd,ab,cd->',four(1j,-1j,1j*yy,-1j*yy),f,sl(k,lo))*yy*(1-yy*yy)/(1+yy*yy)/pk for yy in (.3,.5,.7)]; print('   <axion,axion> y(1-y^2)/(1+y^2) times integrand:',np.round(z,8)); assert np.ptp(np.abs(z))<1e-8

def disc_part():
    rng=np.random.default_rng(1)
    X=np.array([[0,1],[1,0]],float);Z=np.diag([1.,-1]);e=np.array([[0,1],[-1,0]],float);I2=np.eye(2)
    def kr(*a):
        r=np.eye(1)
        for x in a:r=np.kron(r,x)
        return r
    # 8 real antisym? build SO(9) symmetric real 16x16 gammas
    Y=np.array([[0,-1j],[1j,0]])
    P={'I':I2,'X':X,'Y':Y,'Z':Z}
    names=[''.join(s) for s in itertools.product('IXYZ',repeat=4) if s.count('Y')%2==0]
    mats={n:np.real(kr(*[P[c] for c in n])) for n in names if n!='IIII'}
    # find 9 mutually anticommuting
    def grow(cur,cands):
        if len(cur)==9: return cur
        for i,n in enumerate(cands):
            r=grow(cur+[n],[m for m in cands[i+1:] if np.allclose(mats[m]@mats[n]+mats[n]@mats[m],0)])
            if r: return r
        return None
    g9=[mats[n] for n in grow([],list(mats))]
    up=np.array([g.astype(complex) for g in g9]+[1j*np.eye(16)]); lo=np.array([g.astype(complex) for g in g9]+[-1j*np.eye(16)])
    for m in range(10):
        for n in range(10): assert np.allclose(up[m]@lo[n]+up[n]@lo[m],2*(m==n)*np.eye(16))
    def null(): 
        a=rng.normal(size=10)+1j*rng.normal(size=10); b=a[:9]; a[9]=np.sqrt(-np.sum(b*b)+0j); return a
    def sl(v,g): return np.tensordot(v,g,1)
    k=null(); p=null()
    pk=np.sum(p*k)
    lam=sl(k,up)@rng.normal(size=16)   # lower-kslash kills: lambda^beta with (kslash)_{ab}lam^b=0
    assert np.allclose(sl(k,lo)@lam,0)
    f=sl(p,lo)
    def four(z1,z2,z3,z4):
        G=np.einsum
        A=G('mab,mcd->abcd',up,up)/(2*(z1-z2)*(z2-z3)*(z2-z4)*(z3-z4))
        B=G('mac,mbd->abcd',up,up)/(2*(z1-z3)*(z3-z2)*(z3-z4)*(z2-z4))
        C=G('mad,mbc->abcd',up,up)/(2*(z1-z4)*(z4-z2)*(z4-z3)*(z2-z3))
        return -A+B-C
    S2=np.einsum('rab,mbc->rmac',up,lo); sig=(S2-np.swapaxes(S2,0,1))/2   # (gamma^{rm})^a_c
    ksig=np.einsum('r,rmac->mac',k,sig)
    u=np.einsum('mab,b->ma',lo,lam)      # u_{mu a}
    def M(y,x,side):
        zi=1j;zs=side*1j*y   # psi/current side; spin of lambda at -zs
        T=four(1j,-1j,-zs,x)
        K=p*(1/(zs-1j)-1/(zs+1j))*side   # image: J of momentum for antiholomorphic side flips sign
        v=np.einsum('abcd,ab,c->d',T,f,np.einsum('m,ma->a',K,u))
        # current k_r psi^r psi^mu(zs): action -1/2 gamma^{r mu} on each spin field
        kk=side
        for idx,z in ((0,1j),(1,-1j),(2,-zs),(3,x)):
            c=-0.5/(zs-z)*kk
            if idx==0: v=v+c*np.einsum('mac,cbef,ab,me->f',ksig,T,f,u)
            if idx==1: v=v+c*np.einsum('mbc,acef,ab,me->f',ksig,T,f,u)
            if idx==2: v=v+c*np.einsum('mec,abcf,ab,me->f',ksig,T,f,u)
            if idx==3: v=v+c*np.einsum('mfc,abec,ab,me->f',ksig,T,f,u)
        return v
    def Fx(y,side,n=64):
        th=(np.arange(n)+.5)*np.pi/n
        # x = y^(1/2) cot-like
        s=np.sqrt(y); tot=0
        for t in th:
            x=s*np.tan(t-np.pi/2); w=s*(1+np.tan(t-np.pi/2)**2)*np.pi/n
            tot=tot+w*M(y,x,side)
        return tot*(1-y*y)
    H=1e-3; ST=[(1,-2),(-8,-1),(8,1),(-1,2)]
    pi=math.pi
    # kinematics
    k=null();p=null();p=p*(0.37/np.sum(p*k)); pk=np.sum(p*k)
    # ell: null, ell.p=1
    q=null(); ell=q/np.sum(q*p); ellk=np.sum(ell*k)
    lam=sl(k,up)@rng.normal(size=16)
    R=np.einsum('b,lba->la',lam,lo)
    AS1=np.einsum('la,mab->lmb',R,up)
    AS3=np.zeros((10,10,10,10,16),complex)
    def psgn(s):
        s=list(s);g=1
        for i in range(len(s)):
            for j in range(i+1,len(s)):
                if s[i]>s[j]: g=-g
        return g
    base=np.einsum('la,mab,nbc,rcd->lmnrd',R,up,lo,up)
    for s in itertools.permutations(range(3)):
        AS3+=psgn(s)/6*np.transpose(base,(0,)+tuple(1+i for i in s)+(4,))
    pol={'eta':np.eye(10)/math.sqrt(8),'eps':(np.eye(10)-np.outer(ell,p)-np.outer(p,ell))/math.sqrt(8)}
    vec={'p':p,'k':k}
    cache={}
    def matchings(idx):
        if not idx: yield 1,(),(); return
        a=idx[0]; rest=idx[1:]
        # a uncontracted: sign: moving nothing (it goes first in ordered uncontracted list) 
        for sg,pr,un in matchings(rest): yield sg*(-1)**(2*len(pr)),pr,(a,)+un
        for j in range(len(rest)):
            r2=rest[:j]+rest[j+1:]
            for sg,pr,un in matchings(r2): yield sg*(-1)**j,((a,rest[j]),)+pr,un
    def scalar(labels,tens,pr,un,spin,key):
        """labels: tuple of letters per psi op; tens: list of (array,letters)"""
        kk=(labels,key,pr,un)
        if kk in cache: return cache[kk]
        if not spin and not tens and not un and not labels: return 1
        m=dict((l,l) for l in labels)
        def find(l):
            while m[l]!=l:l=m[l]
            return l
        loops=1
        for a,b in pr:
            x,y=find(labels[a]),find(labels[b])
            if x==y: loops*=10
            else: m[x]=y
        ops=[];subs=[]
        for A,L in tens: ops.append(A);subs.append(''.join(find(l) for l in L))
        if spin:
            ul=''.join(find(labels[i]) for i in un)
            if len(un)==1: ops.append(AS1/math.sqrt(2));subs.append(find('l')+ul+'Z')
            elif len(un)==3: ops.append(AS3/math.sqrt(8));subs.append(find('l')+ul+'Z')
            elif len(un)==5: cache[kk]=0; return 0    # contains a symmetric pair
            v=np.einsum(','.join(subs)+'->Z',*ops,optimize=True)
            r=(v/lam)[[0,7,13]].reshape(3,1)*loops
            if np.max(abs(r))<1e-12: r=0
        else:
            r=0 if un else np.einsum(','.join(subs)+'->',*ops,optimize=True)*loops
        cache[kk]=r; return r
    SC=[scalar]
    def corr(ops,mats,mom,spin):
        """ops elementary; mats: dict letter-pair->(name) ; spin: None or (a,x) positions ; mom: list (vec,z)"""
        grp={'b':0,'c':1,'xi':2,'eta':3,'phi':4,'psi':5,'J':6,'sp':7}
        L=[(grp[o[0]],0 if o[0]=='J' else (abs(o[1])%2 if o[0]=='phi' else 1),o) for o in ops]
        sg=1
        for i in range(len(L)):
            for j in range(len(L)-1-i):
                if L[j][0]>L[j+1][0]:
                    if L[j][1] and L[j+1][1]: sg=-sg
                    L[j],L[j+1]=L[j+1],L[j]
        g=[[l[2] for l in L if l[0]==kk] for kk in range(7)]
        bz=[o[1] for o in g[0]];cz=[o[1] for o in g[1]];xz=[o[1] for o in g[2]];ez=[o[1] for o in g[3]]
        ph=[(o[1],o[2]) for o in g[4]]
        if len(cz)!=len(bz)+3 or len(xz)!=len(ez)+1 or sum(q for q,_ in ph)!=(-1 if spin else -2): return 0
        def fer(x,y):
            r=1
            for A in (x,y):
                for i in range(len(A)):
                    for j in range(i+1,len(A)): r=r*(A[i]-A[j])
            for a in x:
                for b in y: r=r/(a-b)
            return r
        r=sg*fer(bz,cz)*fer(xz,ez)
        for i in range(len(ph)):
            for j in range(i+1,len(ph)): r=r*(ph[i][1]-ph[j][1])**(-ph[i][0]*ph[j][0])
        if spin:
            a,x=spin; s2=lambda w:(w-a)*(w-x)
            for q,z in ph: r=r*s2(z)**((q-(q%2))//2)
        ps=[(o[1],o[2]) for o in g[5]]; Js=[(o[1],o[2]) for o in g[6]]
        n=len(ps); lab=tuple(l for l,_ in ps)
        if spin:
            G=lambda w,v: .5*((w-a)*(v-x)+(w-x)*(v-a))/(w-v)
        else: G=lambda w,v:1/(w-v)
        # J part: list of (coef, tensors, key)
        if len(Js)==0: JL=[(1,[],'')]
        else:
            Kc=lambda P:[(nm,sum(s/(P-z) for (v,s,z) in mom if v==nm)) for nm in 'pk']
            JL=[(1/(Js[0][1]-Js[1][1])**2,[(np.eye(10),Js[0][0]+Js[1][0])],'d')] if len(Js)==2 else []
            if len(Js)==2:
                for n1,c1 in Kc(Js[0][1]):
                    for n2,c2 in Kc(Js[1][1]): JL.append((c1*c2,[(vec[n1],Js[0][0]),(vec[n2],Js[1][0])],n1+n2))
            else:
                for n1,c1 in Kc(Js[0][1]): JL.append((c1,[(vec[n1],Js[0][0])],n1))
        tot=0
        for sgn,pr,un in matchings(tuple(range(n))):
            if spin is None and un: continue
            if spin and len(un)%2==0: continue
            f=sgn
            for i,j in pr: f=f*G(ps[i][1],ps[j][1])
            if spin: f=f*(x-a)**((len(un)-3)//2)
            for c,T,key in JL:
                sc=SC[0](lab,T+[(pol[nm] if nm in pol else None,L_) for L_,nm in mats if nm in pol],pr,un,bool(spin),(key,tuple(mats)))
                if spin:
                    if not isinstance(sc,int): tot=tot+f*c*sc
                elif not isinstance(sc,int) or sc: tot=tot+f*c*sc
        return r*tot
    def der(opf,z): return [(c/(12*H),opf(z+kk*H)) for c,kk in ST]
    def X3(P):
        return [(c,[('b',P)]+o+[('phi',2,P)]) for c,o in der(lambda z:[('eta',z)],P)]+der(lambda z:[('b',z),('eta',z),('phi',2,z)],P)
    def Xop(P,l): return X3(P)+[(c,[('c',P)]+o) for c,o in der(lambda z:[('xi',z)],P)]+[(1,[('phi',1,P),('psi',l,P),('J',l,P)])]
    def VNS(z0,ghost,A='m',B='n',cc=None):
        """returns list of (coef,ops, uses_matter)"""
        zb=-z0
        cs=[('c',z0),('c',zb)] if cc is None else cc
        r=[(1,cs+[('phi',-1,z0),('psi',A,z0),('phi',-1,zb),('psi',B,zb)],1)]
        if ghost:
            g=1/math.sqrt(8)
            for c,o in der(lambda z:[('xi',z)],z0): r.append((-c*g,cs+[('phi',-2,z0)]+o+[('eta',zb)],0))
            for c,o in der(lambda z:[('xi',z)],zb): r.append((c*g,cs+[('eta',z0),('phi',-2,zb)]+o,0))
        return r
    def circ(y,s,eps,n,frame='D'):
        """average circle around s*i*y; D=(z-iy)/(z+iy) or flat z"""
        out=[]
        for j in range(n):
            D=eps*cmath.exp(2j*pi*(j+.5)/n)
            z=1j*y*(1+D)/(1-D) if frame=='D' else 1j*y*(1+2*D)
            out.append((1/n,s*z))
        return out

    X0=0.77+0.31j
    def removal(ops,pos,targets):
        """b-contour inserted at index pos: sum over targets (z0,coef) removing c(z0) to the right"""
        out=[]
        for z0,cf in targets:
            sg=1
            for j in range(pos,len(ops)):
                o=ops[j]
                if o[0]=='c' and ((isinstance(z0,str) and len(o)>2) or (not isinstance(z0,str) and len(o)==2 and np.all(abs(o[1]-z0)<1e-12))):
                    out.append((sg*cf,ops[:j]+ops[j+1:])); break
                if not(o[0]=='J' or (o[0]=='phi' and o[1]%2==0)): sg=-sg
            else: raise ValueError
        return out
    def eps_for(y): return 0.45*np.minimum((1-y)/(1+y),0.6)
    def lamth(y,x,side):
        zp=1j*y*side; zs=-zp
        return [('c',1j*y),('c',-1j*y),('phi',-1,zp),('psi','l',zp),('sp',zs),('c',x,'th'),('sp',x)],(zs,x)
    MOM=lambda y:[('p',1,1j),('p',-1,-1j),('k',1,1j*y),('k',-1,-1j*y)]
    def Omega2(y,x,side,rep,n=10,frame='D'):
        """O2 = <xi0 By Bx X(i)X(-i) V_i V_lam V_th>, both PCOs circle averaged at the closed puncture"""
        lt,sp=lamth(y,x,side); V=VNS(1j,rep=='ii'); nm='eta' if rep=='ii' else 'eps'
        e=eps_for(y); tot=0
        for (w1,P1) in circ(1,1,e,n,frame):
            for (w2,P2) in circ(1,-1,e*.8,n,frame):
                for c1,o1 in Xop(P1,'r'):
                    for c2,o2 in Xop(P2,'r' if False else 's'):
                        q=sum(o[1] for o in o1+o2 if o[0]=='phi')
                        if q!=2: continue
                        for cv,ov,mt in V:
                            ops=[('xi',X0)]+o1+o2+ov+lt
                            for a,oa in removal(ops,1,[('th',1)]):
                                for b,ob in removal(oa,1,[(1j*y,1j),(-1j*y,-1j)]):
                                    tot+=w1*w2*c1*c2*cv*a*b*corr(ob,[('mn',nm)] if mt else [],MOM(y),sp)
        return tot
    def Omega1(y,x,side,rep,keep,dest,n=10,frame='D'):
        """O1 = <xi0 Bx [xi(closed, side -keep) - xi(dest)] X(closed, side keep) V_i V_lam V_th>; dest list of (w,P)"""
        lt,sp=lamth(y,x,side); V=VNS(1j,rep=='ii'); nm='eta' if rep=='ii' else 'eps'
        e=eps_for(y); tot=0
        D=[(w,P) for w,P in circ(1,-keep,e*.8,n,frame)]+[(-w,P) for w,P in dest]
        for w1,P1 in circ(1,keep,e,n,frame):
            for c1,o1 in X3(P1):
                for w2,P2 in D:
                    for cv,ov,mt in V:
                        ops=[('xi',X0),('xi',P2)]+o1+ov+lt
                        for a,oa in removal(ops,1,[('th',1)]):
                            tot+=w1*w2*c1*cv*a*corr(oa,[('mn',nm)] if mt else [],MOM(y),sp)
        return tot

    def xgrid(s,n):
        th=(np.arange(n)+.5)*np.pi/n-np.pi/2
        return s*np.tan(th), s/np.cos(th)**2*np.pi/n
    def gl(a,b,n):
        t,w=np.polynomial.legendre.leggauss(n); return .5*(b-a)*t+.5*(a+b),.5*(b-a)*w
    def xset(y0,inner):
        """nodes for |x|<sqrt(y0) or |x|>sqrt(y0)"""
        r=y0**.5; X=[];W=[]
        if inner:
            u0=np.arcsinh(r/y0)
            t,w=gl(-u0,u0,int(16+10*u0)); return y0*np.sinh(t),y0*np.cosh(t)*w
        th0=np.arctan(r); t,w=gl(np.log(r),0,24)   # up to |x|=1 in log
        x=np.exp(t);wx=x*w
        X=np.concatenate([x,1/x]);W=np.concatenate([wx,wx/x**2])
        return np.concatenate([X,-X]),np.concatenate([W,W])
    def strip(y0,n=12):
        # circle with y0<|P|<sqrt(y0): choose radius y0**.75 ; separated widely when y0 small
        r=y0**.75; return [(1/n,r*np.exp(2j*np.pi*(j+.5)/n)) for j in range(n)]
    def wall(y0,side,rep,keep,n=8,ns=12):
        out=[]
        x,w=xset(y0,True);  out.append(-(Omega1(y0,x,side,rep,keep,circ(y0,side,.15,n),n)*w).sum(1))
        x,w=xset(y0,False); out.append(-(Omega1(y0,x,side,rep,keep,strip(y0,ns),n)*w).sum(1))
        return out
    def kap(z):
        r=[]
        for c,o in der(lambda w:[('c',w)],z):
            for c2,o2 in der(lambda w:[('xi',w)],z): r.append((c*c2,[('c',z,'k')]+o+[('phi',-2,z)]+o2))
        return r
    BIG=4000.
    def K():
        tot=0;n=12
        for j in range(n):
            z=1.3*np.exp(2j*np.pi*(j+.5)/n)
            for ce,oe in der(lambda w:[('eta',w)],z):
                js=[('b',z),('eta',z)]+oe+[('phi',2,z)]
                for a,oa in kap(BIG):
                    for b,ob in kap(0.): tot+=-ce*a*b*z/n*corr([('xi',X0)]+oa+js+ob,[],[],None)
        return tot
    def jV(rep,keep,n=8):
        """<xi0 X(closed) V_i kappa(0)>"""
        V=VNS(1j,rep=='ii'); nm='eta' if rep=='ii' else 'eps'; tot=0
        for w1,P1 in circ(1,keep,.3,n):
            for c1,o1 in X3(P1):
                for cv,ov,mt in V:
                    for b,ob in kap(0.): tot+=w1*c1*cv*b*corr([('xi',X0)]+o1+ov+ob,[('mn',nm)] if mt else [],[],None)
        return tot
    def klt(side,n=8,nx=40):
        """int dx <xi0 kappa(inf) Bx X(lam NS side) V_lam V_th>, lam at i"""
        x,w=xgrid(1.,nx); lt,sp=lamth(1.,x,side); tot=0
        for w1,P1 in circ(1,side,.3,n):
            for c1,o1 in X3(P1):
                for b,ob in kap(BIG):
                    ops=[('xi',X0)]+ob+o1+lt
                    for a,oa in removal(ops,1+len(ob),[('th',1)]):
                        tot+=w1*c1*b*a*corr(oa,[],[('k',1,1j),('k',-1,-1j)],sp)
        return (tot*w).sum(1)
    def NN(y,repp,repk,kp,kk,n=10,frame='D'):
        """<xi0 By X(p) X(k) V_p(i) V_k(iy)>"""
        e=eps_for(y)*.5; tot=0
        Vp=VNS(1j,repp=='ii','m','n'); Vk=VNS(1j*y,repk=='ii','t','v')
        for w1,P1 in circ(1,kp,e,n,frame):
            for w2,P2 in circ(y,kk,e*.9,n,frame):
                for c1,o1 in Xop(P1,'r'):
                    for c2,o2 in Xop(P2,'s'):
                        if sum(o[1] for o in o1+o2 if o[0]=='phi')!=2: continue
                        for c3,o3,m3 in Vp:
                            for c4,o4,m4 in Vk:
                                ops=[('xi',X0)]+o1+o2+o3+o4
                                mt=([('mn','eta' if repp=='ii' else 'eps')] if m3 else [])+([('tv','eta' if repk=='ii' else 'epk')] if m4 else [])
                                for b,ob in removal(ops,1,[(1j*y,1j),(-1j*y,-1j)]):
                                    tot+=w1*w2*c1*c2*c3*c4*b*corr(ob,mt,MOM(y),None)
                # PCO on the moving puncture: extra term (A.50) P2'(y) dxi(P2)
                for c1,o1 in X3(P1):
                    for c2,o2 in der(lambda z:[('xi',z)],P2):
                        for c3,o3,m3 in Vp:
                            for c4,o4,m4 in Vk:
                                mt=([('mn','eta' if repp=='ii' else 'eps')] if m3 else [])+([('tv','eta' if repk=='ii' else 'epk')] if m4 else [])
                                tot+=w1*w2*c1*c2*c3*c4*(P2/y)*corr([('xi',X0)]+o1+o2+o3+o4,mt,MOM(y),None)
        return tot
    # --- dilaton (at zd) with RR axion: trace engine through corr by replacing AS tables
    def NR(y,rep,keep,dil_at_i,n=10,frame='D'):
        """axion bispinor f = slash(momentum); dilaton at i with p if dil_at_i else at iy with k"""
        f=sl(k if dil_at_i else p,lo)
        # tables: trace f_{ab} S^a psi.. S^b ; use the spinor slot of corr with lam-> trivial row
        T1=np.einsum('ab,mab->m',f,up)
        base=np.einsum('ab,mac,ncd,rdb->mnr',f,up,lo,up); T3=0
        for s in itertools.permutations(range(3)): T3=T3+psgn(s)/6*np.transpose(base,s)
        cache.clear()
        one=np.ones(16)/16
        # letter 'l' is absent: give AS tables a dummy by monkeypatching scalar
        def scalar2(labels,tens,pr,un,spin,key):
            kk=(labels,key,pr,un)
            if kk in cache: return cache[kk]
            m=dict((l,l) for l in labels)
            def find(l):
                while m[l]!=l:l=m[l]
                return l
            loops=1
            for a,b in pr:
                x,z=find(labels[a]),find(labels[b])
                if x==z: loops*=10
                else: m[x]=z
            ops=[];subs=[]
            for A,L in tens: ops.append(A);subs.append(''.join(find(l) for l in L))
            ul=''.join(find(labels[i]) for i in un)
            if len(un)==1: ops.append(T1/np.sqrt(2))
            elif len(un)==3: ops.append(T3/np.sqrt(8))
            else: raise ValueError
            subs.append(ul); r=np.einsum(','.join(subs)+'->',*ops,optimize=True)*loops
            r=np.array([r]); cache[kk]=r; return r
        old=SC[0]; SC[0]=scalar2
        yd,ya=(1.,y) if dil_at_i else (y,1.)
        e=eps_for(y); tot=0; sp=(1j*ya,-1j*ya)
        V=VNS(1j*yd,rep=='ii'); nm='eta' if rep=='ii' else ('eps' if dil_at_i else 'epk')
        try:
            for w1,P1 in circ(yd,keep,e,n,frame):
                for c1,o1 in Xop(P1,'r'):
                    if sum(o[1] for o in o1 if o[0]=='phi')==0: continue
                    for cv,ov,mt in V:
                        ops=[('xi',X0)]+o1+ov+[('c',1j*ya),('c',-1j*ya)]
                        for b,ob in removal(ops,1,[(1j*y,1j),(-1j*y,-1j)]):
                            tot=tot+w1*c1*cv*b*corr(ob,[('mn',nm)] if mt else [],MOM(y),sp)
        finally:
            SC[0]=old; cache.clear()
        return np.sum(tot)

    ok=lambda a,b,e:np.max(abs(np.asarray(a)-b))<e*(1+np.max(abs(np.asarray(b))))
    # dilaton bulk
    y=.4; x,w=xgrid(y**.5,24); U=10j*pi
    f2=(Omega2(y,x,1,'ii',10)*w).sum(1)/U; t2=1.5*(1-y*y)/y**2+2*pk*((1+y*y)/(y*(1-y*y))-1/(1-y*y)); print('5. bulk (ii)',f2[0].real,t2.real); assert ok(f2,t2,2e-3)
    f1=(Omega2(y,x,1,'eps',10)*w).sum(1)/U; mat=(lam@sl(ell,lo)@sl(p,up)/lam)[[0,7,13]]
    t1=(1-y*y)/y**2-4*ellk*pk/(1-y*y)-pk*mat/(1-y*y); print('   bulk (i) ',f1[0],t1[0]); assert ok(f1,t1,2e-3)
    # theta wall
    y0=1e-4; res={}
    for rep,c in (('eps',1.),('ii',1.5)):
        for keep in (1,-1):
            z=sum(wall(y0,1,rep,keep))[0]/U+c/y0; res[rep,keep]=z.real; print('6. disc wall',rep,'kept side',keep,': -%.1f L^2 %+.3f'%(c,z.real))
            assert abs(z-(1-keep))<.03
    k_=K(); print('7. <kappa|Q|kappa> =',k_.real); assert abs(k_+2)<1e-3
    c=klt(1)[0]
    for rep in ('eps','ii'):
        for keep in (1,-1):
            e=(jV(rep,keep)*c/k_/U).real; print('   kappa exchange',rep,keep,round(e,3),' wall+exchange =',round(e+res[rep,keep],3)); assert abs(e-keep)<.01 and abs(e+res[rep,keep]-1)<.03
    # two-point functions
    y=.4
    for rep,t in (('ii',0.),('eps',ellk)):
        for dai in ((True,False) if rep=='ii' else (True,)):
            r=NR(y,rep,1,dai)/(-32*pk); T=(1+y*y)/(y*(1-y*y))+t/(1-y*y); print('8. <dilaton',rep,', axion>',r,T); assert ok(r,T,1e-4)
    v=pk; s=2*pk; X=(1+y*y)/y
    r=NN(y,'ii','ii',1,1,n=7); cc=[-448+704*v,-672+576*v,-336-16*v,-56-64*v,16*v,8*v]
    T=sum(cc[j]*X**j for j in range(6))*((1-y*y)/y)/(X*X-4)**3/y; print('9. <dil(ii),dil(ii)>',r,T); assert ok(r,T,2e-3)

def constants():
    """finite parts, analytic in s = alpha' p.k at y=1; I = s int (1+y^2)/(y(1-y^2)) R^s, int R^s/(1-y^2) = 1/(2s), R=(1-y)/(1+y)"""
    y,s=sp.symbols('y s',positive=True); v=s/2; X=(1+y**2)/y
    D=lambda G:sp.diff(G,y)-2*s/(1-y**2)*G          # R^-s d/dy (G R^s)
    # int (1-y^2)/y^2 R^s = 1/y0 - 2s - 2 I ; 1/y0 = L^2
    assert sp.simplify(D(-(1/y+y))-(1-y**2)/y**2-2*s*(1+y**2)/(y*(1-y**2)))==0
    # dilaton(ii)-dilaton(ii), changers on one side: r = 4 s(1+y^2)/(y(1-y^2)) + D(G), constant = -G(0)/4
    c=[-448+704*v,-672+576*v,-336-16*v,-56-64*v,16*v,8*v]
    r=sum(c[j]*X**j for j in range(6))*((1-y**2)/y)/(X**2-4)**3/y
    G=-4*(y**4-4*y**3+13*y**2-4*y+1)/(1-y)**4
    assert sp.simplify(r-4*s*(1+y**2)/(y*(1-y**2))-D(G))==0
    c22_bulk=-G.subs(y,0)/4; c22=c22_bulk-1         # kappa exchange -1 for same-side changers
    assert c22_bulk==1
    H=sp.Rational(1,2)
    # A(ii) = 3/2(-2I) + I - 1/2 + 1 ; A(i) = -2I - l.k - 1/4 + 1 (trace of lslash pslash /16 = l.p = 1)
    lk=sp.symbols('lk')
    th={'(ii)':16*((-H+1)+0+c22),'(i)':16*((1-lk-sp.Rational(1,4))+lk/2+(lk/2+c22)),'axion':16*H}
    return {k:sp.expand(z) for k,z in th.items()}
if __name__=='__main__':
    W=torus_part(); axion_part(); disc_part(); th=constants()
    print('10. theta map in S units, multiples of pi:',th); assert th['(ii)']==8 and th['(i)']==12 and th['axion']==8
    print('\nRESULT   wall              theta map   sum')
    print('(i)      16 L - 8 pi       12 pi       16 L + 4 pi'); print('(ii)     24 L - 8 pi        8 pi       24 L'); print('axion    0                  8 pi        8 pi')
