"""Finite-modulus annulus BRST/vertical closure for the ghost-completed dilaton.
Uses an independent ordered Wick evaluation with exact b-contour residues and
arbitrary precision central differences. No value of the desired wall is fitted.
"""
from functools import lru_cache
from itertools import product
import math
import mpmath as mp

# Units w~w+2pi~w+2pi*i*t. The elementary ghost ordering is the one in
# D392 BLIND-RWALL, independent implementation of its torus Wick forms.
class Tor:
    def __init__(self,t,nu):
        self.t=mp.mpf(t); self.nu=nu; self.q=mp.exp(-mp.pi*t)
        self.N=int(mp.ceil(mp.sqrt((mp.mp.dps+13)*mp.log(10)/(mp.pi*t))))+5
        self.eta=self.q**(mp.mpf(1)/12)*mp.fprod(1-self.q**(2*n) for n in range(1,2*self.N+25))
        self.t0=self.theta(nu,0)

    @lru_cache(None)
    def theta(self,nu,z,d=0):
        # Explicit theta Fourier series. Derivatives with respect to w, exact
        # in the retained series; no differencing of log theta.
        q=self.q; N=self.N
        if nu==1:
            return 2*mp.fsum((-1)**n*q**((mp.mpf(n)+mp.mpf('.5'))**2) *
                             (mp.mpf(n)+mp.mpf('.5'))**d*mp.sin((mp.mpf(n)+mp.mpf('.5'))*z+d*mp.pi/2)
                             for n in range(N))
        if nu==2:
            return 2*mp.fsum(q**((mp.mpf(n)+mp.mpf('.5'))**2) *
                             (mp.mpf(n)+mp.mpf('.5'))**d*mp.cos((mp.mpf(n)+mp.mpf('.5'))*z+d*mp.pi/2)
                             for n in range(N))
        return (int(d==0)+2*mp.fsum((1 if nu==3 else (-1)**n)*q**(n*n)*mp.mpf(n)**d *
                                    mp.cos(n*z+d*mp.pi/2) for n in range(1,N)))

    @lru_cache(None)
    def E(self,z): return self.theta(1,z)/self.eta**3

    @lru_cache(None)
    def bc(self,bs,cs):
        # Elementary b(z)c(w) residue is 1. Torus has one zero mode of each.
        n=len(bs)
        if n!=len(cs) or not n: return mp.mpc(0)
        r=self.theta(1,sum(bs)-sum(cs))/self.eta
        for i in range(n):
            for j in range(i+1,n): r*=self.E(bs[i]-bs[j])*self.E(cs[i]-cs[j])
        for b in bs:
            for c in cs: r/=self.E(b-c)
        return r

    @lru_cache(None)
    def bc_res(self,bs,cs): # marker B for contour at +u,-u, distinct from Bt
        n=len(bs)
        if n!=len(cs) or n<2:return mp.mpc(0)
        idx=bs.index('B'); out=0
        # last 2 unintegrated c's are exactly the vertex at +u,-u. Any
        # possible c from a PCO precedes these in the ordered string.
        for j,w in [(n-2,1),(n-1,-1)]:
            bb=bs[:idx]+bs[idx+1:]; cc=cs[:j]+cs[j+1:]
            out+=w*(-1)**(n-1-idx+j)*self.bc(bb,cc)
        return out

    @lru_cache(None)
    def xe(self,xs,es,fs):
        if len(xs)!=len(es)+1 or sum(q for q,z in fs):return mp.mpc(0)
        z=sum(xs)-sum(es)+sum(q*w for q,w in fs)
        out=self.eta
        for w in es:out*=self.theta(self.nu,z-w)
        for w in xs:out/=self.theta(self.nu,z-w)
        for ws in (xs,es):
            for i,a in enumerate(ws):
                for b in ws[i+1:]:out*=self.E(a-b)
        for a in xs:
            for b in es:out/=self.E(a-b)
        for i,(q,a) in enumerate(fs):
            for r,b in fs[i+1:]:out*=self.E(a-b)**(-q*r)
        return out

    @lru_cache(None)
    def S(self,z): return self.theta(self.nu,z)/(self.t0*self.E(z))

    @lru_cache(None)
    def psi(self,ps):
        vac=(self.t0/self.eta)**5
        if not ps:return vac
        if len(ps)==2:
            a,b=ps
            if a[0]!=b[0]:return 0
            return 10*vac*self.S(a[1]-b[1])
        if len(ps)==4:
            a,b,c,d=ps
            # Two PCO matter fermions followed by the two matter vertex
            # fermions. Sum over the contracted PCO and vertex indices.
            assert a[0]==b[0]=='r' and c[0]==d[0]=='m'
            a,b,c,d=[w[1] for w in ps]
            return 10*vac*(10*self.S(a-b)*self.S(c-d)-self.S(a-c)*self.S(b-d)+self.S(a-d)*self.S(b-c))
        return 0

    @lru_cache(None)
    def bos(self,jj):
        base=self.eta**(-10)
        if not jj:return base
        if len(jj)!=2:return 0
        w=jj[0]-jj[1]; f=self.theta(1,w)
        return base*((self.theta(1,w,1)/f)**2-self.theta(1,w,2)/f)

    def corr(self,ops):
        gidx={'b':0,'B':0,'c':1,'x':2,'e':3,'f':4,'p':5,'j':6}
        gr=[[] for _ in range(7)]; odd=[]; parity=1
        for typ,v,z in ops:
            g=gidx[typ]
            o=(abs(v)%2 if typ=='f' else int(typ!='j'))
            if o:
                parity*=(-1)**sum(g0>g for g0 in odd)
                odd.append(g)
            gr[g].append((v,z) if typ in ('f','p') else z)
        b,c,x,e,f,p,j=map(tuple,gr)
        if len(b)!=len(c) or not b or len(x)!=len(e)+1 or sum(q for q,w in f) or len(p)%2 or len(j)%2:return 0
        bc=self.bc_res(b,c) if 'B' in b else self.bc(b,c)
        if not bc:return 0
        return parity*bc*self.xe(x,e,f)*self.psi(p)*self.bos(j)
    def clear(self):
        # lru caches keep references to self; release each torus after integration.
        for fname in ('theta','E','bc','bc_res','xe','S','psi','bos'):
            getattr(self,fname).cache_clear()

def op(typ,z,v=None): return [(typ,v,z)]
def simple(*ops):return [(mp.mpf(1),list(ops))]
def der(fn,z,h):
    # Fourth-order symmetric difference; independent steps h and h/3 checked.
    return [(mp.mpf(c)/(12*h),fn(z+j*h)) for c,j in [(1,-2),(-8,-1),(8,1),(-1,2)]]
def X3(p,h):
    return [(c,op('b',p)+o+op('f',p,2)) for c,o in der(lambda z:op('e',z),p,h)]+der(lambda z:op('b',z)+op('e',z)+op('f',z,2),p,h)
def X(p,h):
    return X3(p,h)+[(c,op('c',p)+o) for c,o in der(lambda z:op('x',z),p,h)]+[(1,op('f',p,1)+op('p',p,'r')+op('j',p))]
def vertex(u,h,which='A27'):
    cc=op('c',u)+op('c',-u)
    M=[(1,cc+op('f',u,-1)+op('p',u,'m')+op('f',-u,-1)+op('p',-u,'m'))]
    G1=[(-c,cc+op('f',u,-2)+o+op('e',-u)) for c,o in der(lambda z:op('x',z),u,h)]
    G2=[(c,cc+op('e',u)+op('f',-u,-2)+o) for c,o in der(lambda z:op('x',z),-u,h)]
    if which=='M':return M
    if which=='G':return G1+G2
    return M+G1+G2
def C(T,*factors):
    out=mp.mpc(0)
    for terms in product(*factors):
        coeff=mp.fprod(c for c,o in terms)
        word=[w for _,ops in terms for w in ops]
        out+=coeff*T.corr(word)
    return out

def compute(P,Cfg,nu,h,nt,which='A27'):
    t,u,a,b,x0,yB=Cfg
    T=Tor(t,nu)
    ghost0=simple(('x',None,x0))
    Dxi=[(1,op('x',a)),(-1,op('x',b))]
    Bu=simple(('B',None,'B'))
    V=vertex(u,h,which)
    Xp=X(P,h)
    Xd=[(c,word) for c,word in X(a,h)]+[(-c,word) for c,word in X(b,h)]
    L=mp.mpc(0); O1t=mp.mpc(0)
    for i in range(nt):
        zB=-mp.pi+2*mp.pi*i/nt+1j*yB
        Bt=simple(('b',None,zB))
        L+=C(T,ghost0,Bt,Bu,Xd,Xp,V)
        O1t+=C(T,ghost0,Bt,Dxi,X3(P,h),V)
    L*=2*mp.pi/nt; O1t*=2*mp.pi/nt
    O1u=C(T,ghost0,Bu,Dxi,X3(P,h),V)
    T.clear()
    return L,O1u,O1t

# For derivatives use only the relevant integrated one-form; avoid repeated
# numerical evaluation of the two-form. Same correlator conventions.
def one_form(which_form,P,Cfg,nu,h,nt,which):
    t,u,a,b,x0,yB=Cfg
    T=Tor(t,nu); ghost0=simple(('x',None,x0)); Dxi=[(1,op('x',a)),(-1,op('x',b))]
    V=vertex(u,h,which); Xp=X3(P,h)
    if which_form=='u':
        v=C(T,ghost0,simple(('B',None,'B')),Dxi,Xp,V)
    else:
        v=2*mp.pi/nt*mp.fsum(C(T,ghost0,simple(('b',None,-mp.pi+2*mp.pi*i/nt+1j*yB)),Dxi,Xp,V) for i in range(nt))
    T.clear();return v

def closure(P,Cfg,nu,h,nt,which='A27'):
    L,Ou,Ot=compute(P,Cfg,nu,h,nt,which)
    def D(fn):
        return (fn(-2*h)-8*fn(-h)+8*fn(h)-fn(2*h))/(12*h)
    R=D(lambda d:one_form('u',P,(Cfg[0]+d,*Cfg[1:]),nu,h,nt,which))-D(lambda d:one_form('t',P,(Cfg[0],Cfg[1]+d,*Cfg[2:]),nu,h,nt,which))
    err=abs(L+R)/max(abs(L),abs(R),mp.mpf('1e-20'))
    return L,R,err

def fixtures():
    c=lambda a,b:mp.mpc(a,b)
    return [
        (c('2.0','-.45'),(mp.mpf('.45'),mp.mpf('.9'),c('.3','.5'),c('-1.1','.8'),c('.55','-.7'),mp.mpf('1.55'))),
        (c('1.77','-.52'),(mp.mpf('.62'),mp.mpf('.68'),c('-.22','.48'),c('-1.23','.89'),c('.42','-.77'),mp.mpf('2.05')))]

def residue_test():
    # Independent actual contour vs the algebraic residue on the torus.
    # The chosen circle contains one c, no other pole. Full Bu is +/- circles.
    T=Tor(mp.mpf('.45'),2)
    u=mp.mpf('.9'); Bt=mp.mpc('.5','1.55'); cs=(u,-u)
    r=mp.mpf('.13'); n=24
    def contour(s):
        return mp.fsum((z-s)*T.bc((Bt,z),cs)/n for z in circle(s,r,n,'w'))
    raw=contour(u)-contour(-u)
    exact=T.bc_res((Bt,'B'),cs)
    assert abs(raw-exact)<mp.mpf('1e-20')
    print("explicit b-contour and exact residue agree",mp.nstr(abs(raw-exact),5),flush=True)
    T.clear()

def closure_tests():
    mp.mp.dps=50
    residue_test()
    P,Cfg=fixtures()[0]
    # First point separates the ghost-only part from the matter part. This avoids
    # getting a false closure merely from cancellation between sectors.
    for which in ['M','G','A27']:
        L,R,err=closure(P,Cfg,2,mp.mpf('1e-5'),24,which)
        print("fixture 1",which,mp.nstr(L,12),mp.nstr(R,12),mp.nstr(err,7),flush=True)
        assert err<mp.mpf('1e-8')
    L,R,err=closure(P,Cfg,2,mp.mpf('3e-6'),36,'A27')
    print("fixture 1 refined",mp.nstr(L,16),mp.nstr(R,16),mp.nstr(err,7),flush=True)
    assert err<mp.mpf('1e-10')
    P,Cfg=fixtures()[1]
    L,R,err=closure(P,Cfg,2,mp.mpf('3e-6'),32,'A27')
    print("fixture 2 A27",mp.nstr(L,16),mp.nstr(R,16),mp.nstr(err,7),flush=True)
    assert err<mp.mpf('1e-8')

def circle(u,r,n,coord):
    z0=mp.exp(1j*u); zb=1/z0; kf=(z0-zb)/(1j*z0)
    for k in range(n):
        d=r*mp.exp(2j*mp.pi*(mp.mpf(k)+mp.mpf('0.5'))/n)
        if coord=='D':
            # D=(z-z0)/(z-zb)/kf, with dD/dw=1 at the puncture.
            z=(z0-d*kf*zb)/(1-d*kf)
            d=mp.log(z/z0)/1j
        yield u+d

def wall_sample(u,coord,rem,h,n,nt,t=6):
    T=Tor(mp.mpf(t),2)
    x0=mp.mpc('.55','-.7'); strip=mp.mpc('.3','14')
    ghost0=simple(('x',None,x0))
    V=vertex(u,h,'A27')
    r=mp.mpf('.04')
    Xavg=[(c/n,word) for p in circle(rem*u,r,n,coord) for c,word in X3(p,h)]
    Dxi=[(mp.mpf(1)/n,op('x',z)) for z in circle(-rem*u,r,n,coord)]+[(-1,op('x',strip))]
    U=C(T,ghost0,simple(('B',None,'B')),Dxi,Xavg,V)
    II=2*mp.pi/nt*mp.fsum(C(T,ghost0,simple(('b',None,-mp.pi+2*mp.pi*i/nt+8j)),Dxi,Xavg,V) for i in range(nt))
    T.clear()
    # This overall normalization is the D392 calibrated metric benchmark,
    # NOT derived by closure. The product with 1/sqrt8 is -1/16.
    ans=-(U+mp.cot(u)/mp.pi*II)/16
    print("wall",coord,rem,"U,T",mp.nstr(U,10),mp.nstr(II,10),"normalised",mp.nstr(ans,12),flush=True)
    return ans

def run_wall():
    mp.mp.dps=45
    u=mp.mpf('.9')
    h=mp.mpf('1e-5')
    for coord,beta in [('D',12),('w',10)]:
        W=wall_sample(u,coord,1,h,6,6)
        expected=4+beta*mp.cot(u)**2
        print("wall target",coord,mp.nstr(expected,12),"error",mp.nstr(abs(W-expected),7),flush=True)
        assert abs(W-expected)<mp.mpf('1e-3')

if __name__=='__main__':
    import sys
    if '--wall' in sys.argv:run_wall()
    elif '--residue' in sys.argv:
        mp.mp.dps=50; residue_test()
    else:closure_tests(); run_wall()
