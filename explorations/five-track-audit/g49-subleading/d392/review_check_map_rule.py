#!/usr/bin/env python3
"""Referee's checks of MAP-RULE.md and check_map_rule.py (REVIEW-MAP-RULE.md).  Claude Opus 5.6, 1 January 2027.  About a minute.
Loads the first part of check_map_rule.py (the correlator engine) without running its checks; the spin-field rule of that engine is tested here
against a separate calculation (Ramond-sector Wick rule with Clifford zero modes).  Everything else below is new: one smooth changer path for the
whole wall, kappa^1 exchange computed directly, and an axion in potential form.  NUMERICAL, not proofs.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import itertools, time
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'check_map_rule.py')).read()
exec(compile(src[:src.index('# ---- 1. BRST contour')],'engine','exec'))
VXs=lambda rep,p,l:VA(1j,p) if rep=='A' else VPOT(1j,p,l) if rep=='P' else VD(1j,rep,p,l)
# ---- 1. how many changers each disc needs: Moosavian, Sen, Verma (1907.10632) eq. (2.4), g=0, b=1
pco=lambda mc=0,nr=0,rr=0,mo=0,no=0:-2+2*mc+1.5*nr+rr+mo+.5*no     # mc NSNS, nr NSR or RNS, rr RR, mo open NS, no open R
assert pco(mc=2,no=2)==3
corner=(pco(mc=1,mo=1),pco(mo=2,no=2),pco(mc=1,mo=1));assert corner==(1,1,1)
assert (pco(mc=1,mo=1),pco(mc=1,mo=1,no=2))==(1,2) and 2*pco(mc=1,no=2)+1==3        # both thetas with G; one each, plus one on the R propagator
say('1. changers needed in the corner X | theta theta | G:',corner,'; straight path L- -> D- leaves (2, 0, 1)')
# ---- 2. spin-field rule of the engine against Ramond-sector Wick + Clifford
def word(w):
    """value of one word; positions may be arrays; the last two lattice operators are the thetas"""
    L=[o for o in w if o[0]=='L'];tt=np.sum([o[2] for o in L],axis=0)
    if np.abs(tt[:5]).max()>1e-9 or abs(tt[5]+2)>1e-9:return None
    G=bcf([o[1] for o in w if o[0]=='b'],[o[1] for o in w if o[0]=='c']);X=None if G is None else etaxi([o for o in w if GR[o[0]]==2])
    if X is None:return None
    A=sortsign([o for o in w if not any(o is t for t in L[-2:])])*G*X
    for i in range(len(L)):
        for j in range(i+1,len(L)):
            e=dot(L[i][2],L[j][2]);A=A*eps(L[i][2],L[j][2])
            if e:A=A*(L[i][1]-L[j][1])**e
    return A
def rsec(vs,zs,q,x1,x2):
    n=len(vs);r=lambda z:np.sqrt((z-x1)/(z-x2)+0j);h=[r(z)*(z-x2) for z in zs];T=[0]
    pr=lambda i,j:.5*(r(zs[i])/r(zs[j])+r(zs[j])/r(zs[i]))/(zs[i]-zs[j])*vd(vs[i],vs[j])
    def anti(I):
        M=0
        for p in itertools.permutations(range(len(I))):
            s=np.linalg.det(np.eye(len(I))[list(p)]);m=np.eye(16)
            for j,i in enumerate(p):m=m@(gs if j%2==0 else gts)(vs[I[i]])
            M=M+s*m/math.factorial(len(I))
        return M
    def rec(rest,zero,c):
        if not rest:
            if len(zero)%2:T[0]=T[0]+c*np.prod([((x2-x1)/2+0j)**.5/h[i] for i in zero])*anti(zero)
            return
        rec(rest[1:],zero+[rest[0]],c)
        for m in range(1,len(rest)):rec(rest[1:m]+rest[m+1:],zero,c*(-1)**(m-1)*pr(rest[0],rest[m]))
    rec(list(range(n)),[],1.)
    return T[0]*np.prod([(zs[i]-zs[j])**(-q[i]*q[j]) for i in range(n) for j in range(i+1,n)])*np.prod([h[i]**q[i] for i in range(n)])
import math
rg=np.random.default_rng(3);w_=0;cs=[]
for q in ((-1,-1,1),(-1,-1,-1,1,1),(-1,-1,-1,-1,1,1,1)):
    n=len(q);vs=[]
    for i in range(n):v=np.zeros(10);v[rg.choice(10,2,replace=False)]=rg.normal(size=2);vs.append(v)
    zs=rg.normal(size=n)+1j*rg.normal(size=n);A=np.zeros((16,16),complex)
    for idx in itertools.product(*[np.nonzero(v)[0] for v in vs]):
        c=np.prod([v[i]*(cV[i] if s<0 else cP[i]) for v,i,s in zip(vs,idx,q)]);L=[('L',z,Vm[i] if s<0 else Vp[i]) for z,i,s in zip(zs,idx,q)]
        for a in range(16):
            for b in range(16):
                r=word([('c',.1),('c',.5),('c',.9)]+L+[('L',.7,S_[a]),('L',-.4,S_[b])])
                if r is not None:A[a,b]+=c*r
    B=rsec(vs,zs,q,.7,-.4);i=np.unravel_index(np.abs(B).argmax(),B.shape);cs.append(A[i]/B[i]*(-1)**sum(s>0 for s in q));w_=max(w_,np.abs(A-B*A[i]/B[i]).max()/np.abs(A).max())
near(cs,[cs[0]]*3,1e-12);assert w_<1e-12;say('2. 3, 5 and 7 fermions between two spin fields, lattice against Clifford: %.0e, one common constant'%w_)
# ---- 3. one smooth path for the changer over the whole wall y=y0, legal in every region; no cuts
g_=lambda x,y0:np.sqrt((x*x+y0*y0)/(1+x*x))
def P3(x1,x2,y0):q=np.sqrt(g_(x1,y0)*g_(x2,y0));return -1j*q/(1+q)   # ~y0 with G, geometric mean in the neck, O(1) with X
def grid(lo,hi,n):
    S=np.linspace(lo,hi,n[0]);D=(np.arange(-n[1],n[1])+.5)*((hi-lo)/n[1]);U,V=np.meshgrid(S,D,indexing='ij');a=np.exp(U+V/2).ravel();b=np.exp(U-V/2).ravel()
    ok=(np.maximum(a,b)<np.exp(hi))&(np.minimum(a,b)>np.exp(lo));return a[ok],b[ok],(S[1]-S[0])*(D[1]-D[0])
def dens(VX_,VG,mm,pc,P,th,x1,x2,pre,need):
    """pointwise density; pre(rep) gives the leftmost words; P: extra changer at a point that depends on x1,x2"""
    N=len(x1);Ps,w0=pgrid(pc);ng=len(Ps[0]);rep=lambda a:np.repeat(np.asarray(a,complex),ng);Ps=[np.tile(p_,(N,1)).ravel() for p_ in Ps];pc=list(pc)
    if P is not None:pc.append(PCO(None,'N',0,1));Ps.append(rep(P))
    t=[('L',rep(x1),S_[th[0]]),('L',rep(x2),S_[th[1]])];o=0
    for c1,w1 in pcowords(pc,Ps,mm,need):
        for cx,wx in VX_:
            for cg,wg in VG:
                for c0,wp in pre(rep):
                    r=word(wp+w1+wx+wg+t)
                    if r is not None:o=o+w0*c1*cx*cg*c0*r
    return np.broadcast_to(o,(N*ng,)).reshape(N,ng).sum(1)
_pt=pterms
def pterms(q,P,mom):       # a changer at a point, not averaged on a circle: -1/4 d(b eta e^2phi) by central difference
    if q.leg!='N':return _pt(q,P,mom)
    h=1e-4*np.abs(P);F=[t for t in _pt(PCO(1j,'N',0,1),P,mom) if not(t[1]=='F3' and t[3][1][0]=='eta')]
    return F+[(2,'F3',s/(2*h),[('b',P+s*h),('eta',P+s*h),('L',P+s*h,TWO)]) for s in (1,-1)]
def wall(y0,d,rep_='l',pl=1,n=(75,38),s=.005):
    """<[xi(-i y0)-xi(P3)] ...>, kept changers d and L+"""
    p,k,l=kin(s);v,w=pol(pl,s);th,H=sector(k,v,w);a,b,h=grid(np.log(y0)-9,9,n);t=0
    for s1 in (1,-1):
        for s2 in (1,-1):
            x1,x2=s1*a,s2*b;P=P3(x1,x2,y0);pre=lambda rep:[(1.,[('Dxi',[(1,'pt',rep(np.full(len(a),-1j*y0))),(-1,'pt',rep(P))])])]
            t+=np.sum(dens(VXs(rep_,p,l),VB(1j*y0,v,w),mom(p,k,y0),mkp((d,'L+'),y0,3),None,th[0],x1,x2,pre,3)*a*b)*h
    return (t/H[th[0]]/N2).real
kD={d:amp(None,VD(1j,'l',*kin(0.)[::2]),[],(d,),1.,[()],None,None,pre=(kapw(0.),-2),strip=False)[()].real for d in ('D+','D-')}
def kap(d,n=60,pl=1):
    """(1/2)<D kappa><kappa(0) L+ X(P3) G theta theta>, G at i; P3 is the same path seen from G, x -> -1/x"""
    k=kin(0.)[1];v,w=pol(pl,0.);th,H=sector(k,v,w);a,b,h=grid(-28,14,(n*2,n));t=0
    for s1 in (1,-1):
        for s2 in (1,-1):
            x1,x2=s1*a,s2*b;P=-1j*np.sqrt(a*b)/((1+a*a)*(1+b*b))**.25
            t+=np.sum(dens([(1.,[])],VB(1j,v,w),[(k,1j,1),(k,-1j,-1)],mkp(('L+',),1.,5),P,th[0],x1,x2,lambda rep:kapw(0.,1e-6),3)*a*b)*h
    return (.5*kD[d]*t/H[th[0]]/N2).real
Y=np.array([1e-4,1e-5,1e-6]);M=np.array([Y**0,Y**.5,Y**.5*np.log(Y)]).T   # bulks (D+-,L+,L-) are quoted from check_map_rule.py
for rep_,pl,d,BULK in (('l',1,'D+',-3.48),('l',1,'D-',-3.48),('l',3,'D-',-5.48),('0',1,'D+',-4.)):
    W=np.linalg.solve(M,[wall(y,d,rep_,pl) for y in Y])[0];K=kap(d,pl=pl);near(W+K,0,.02)
    say('3. %s vertex, polarisation %d, kept changer %s: bulk %.2f, wall %+.3f, kappa^1 %+.3f, total %.3f'%({'l':'l','0':'(A.27)'}[rep_],pl,d,BULK,W,K,BULK+W+K))
# ---- 4. both G changers on one side: kappa^1 exchange computed
k=kin(0.)[1];v,w=pol(1,0.);th,H=sector(k,v,w);a,b=xg(1.,40,.25),xg(1.,40,.75);KK={}
for nm in (('L+','L+'),('L+','L-')):
    r=amp(None,VB(1j,v,w),[(k,1j,1),(k,-1j,-1)],nm,1.,th,[a[0],b[0]],[a[1],b[1]],pre=(kapw(0.),-2),strip=False,n=7)[th[0]]/H[th[0]]/N2;KK[nm]=[(.5*kD[d]*r).real for d in ('D+','D-')]
near(KK['L+','L+'],[16,-16],.01);near(KK['L+','L-'],0,.01)
say('4. kappa^1 exchange for D+, D-: (L+,L+)',np.round(KK['L+','L+'],3),'(L+,L-)',np.round(KK['L+','L-'],3),'; totals',np.round([-19.48+KK['L+','L+'][0],12.52+KK['L+','L+'][1]],3))
def near_kappa(r1,P):     # both thetas inside r1 of kappa^1, second changer moving with the pair
    a,b,h=grid(-14,np.log(r1),(60,60));ok=np.hypot(a,b)<r1;a,b=a[ok],b[ok];return .5*kD['D+']*sum(np.sum(dens([(1.,[])],VB(1j,v,w),[(k,1j,1),(k,-1j,-1)],mkp(('L+',),1.,5),P(a,b),th[0],s1*a,s2*b,lambda rep:kapw(0.,1e-6),3)*a*b)*h for s1 in (1,-1) for s2 in (1,-1)).real/(H[th[0]]*N2).real
nk=[near_kappa(r,lambda a,b:-1j*np.hypot(a,b)) for r in (.1,.01)];assert abs(nk[1])<.1 and abs(nk[1])<.2*abs(nk[0]);say('   extra from a changer on the pair inside r1=0.1, 0.01 of kappa^1:',np.round(nk,3),'-> 0, so this principal value is safe')
# ---- 5. axion in potential form, (-3/2,-1/2) with C = l-slash p-slash.  One-theta number first, then two thetas predicted from it
def VPOT(z,p,l):
    f=gts(p);o=defaultdict(complex)
    for a in range(16):
        for b in range(16):
            for i in range(10):
                t=np.array(Vm[i])+S_[a]
                if abs(f[a,b])>1e-12 and l[i]!=0 and np.abs(np.abs(t[:5])-.5).max()<1e-9:o[tuple(t),b]+=l[i]*f[a,b]*eps(Vm[i],S_[a])*cV[i]
    return [(c,[('c',z),('c',-z),('L',z,t),('L',-z,S_[b])]) for (t,b),c in o.items() if abs(c)>1e-12]
p,k,l=kin(0.);kP={d:amp(None,VPOT(1j,p,l),[],(d,),1.,[()],None,None,pre=(kapw(0.),-2),strip=False).get((),0).real for d in ('D+','D-')}
def one(d):
    chi=sum((.6+.1*j)*np.eye(16)[SI[w]] for j,w in enumerate([(.5,.5,.5,.5,.5),(-.5,-.5,.5,.5,.5),(-.5,.5,-.5,.5,.5),(.5,-.5,-.5,.5,.5)]));lk=E(6);tt=[(i,) for i in range(16)];ys=(.3,.38,.47,.56,.66,.35)
    st=lambda p,k,l:(lambda lam:(lam,np.array([lam,gs(l)@gts(p)@lam,gs(p)@gts(lk)@lam,gs(l)@gts(lk)@lam]).T))(gs(k)@chi)
    def pr(r,S):v=np.array([r.get(t,0) for t in tt]);c=np.linalg.lstsq(S,v,rcond=None)[0];assert np.abs(S@c-v).max()<1e-6*max(1e-6,np.abs(v).max());return c
    def f(s):p,k,l=kin(s);lam,S=st(p,k,l);return finite(ys,[pr(bulk(VPOT(1j,p,l),lambda z:VLam(z,1,lam,k,lk),p,k,(d,'L+'),y,tt),S) for y in ys],s,(-1,1))
    o=[f(s) for s in (.02,.04)];n1=(2*o[0]['log']-o[1]['log'])[0]/-4;p,k,l=kin(0.);lam,S=st(p,k,l);x,w=xg(1.,40)
    K=pr(amp(None,VLam(1j,1,lam,k,lk),[(k,1j,1),(k,-1j,-1)],('L+',),1.,tt,[x],[w],pre=(kapw(0.),-2),strip=False),S)
    return ((2*o[0]['fin']-o[1]['fin']+.5*kP[d]*K)/n1).real
def two(n,nm,ys=(.13,.19,.26,.34,.43,.53,.64,.3),pw=(-5,-3,-1,1,3)):
    def f(s):
        p,k,l=kin(s);v,w=pol(n,s);th,H=sector(k,v,w);return finite(ys,[bulk(VPOT(1j,p,l),lambda z:VB(z,v,w),p,k,nm,y,th)[th[0]]/H[th[0]] for y in ys],s,pw)
    o=[f(s) for s in (.02,.04)];return ((2*o[0]['fin']-o[1]['fin'])/((2*o[0]['log']-o[1]['log'])/-8)).real[0]
def pred(n,c):        # c = one-theta total (scalar, l p) for half a dilatino, two-point part -4;  r = 2 (c - c_2pt)
    p,k,l=kin(0.);v,w=pol(n,0.);th,H=sector(k,v,w);r=2*(c[0]+4)*np.eye(16)+2*c[1]*gs(l)@gts(p);return ((-8*H+r@H+H@r.T)[th[0]]/H[th[0]]).real
say('5. potential axion, <C kappa> for D+, D-:',np.round([kP['D+'],kP['D-']],3))
for d,ns in (('D+',(1,)),('D-',(1,2,3))):
    c=one(d);say('   one theta, changer',d,': %.4f %+.4f l-slash p-slash'%(c[0],c[1]))
    for n in ns:t=two(n,(d,'L+','L-'));near(t,pred(n,c),.01);say('   two thetas,',d,'polarisation',n,': %.4f, map rule from that one-theta number: %.4f'%(t,pred(n,c)))
# ---- 6. signs in the thesis, from the printed equations

A=(1/(128*pi))/(-1/256);near(A,-2/pi,1e-12);near((2**.5*pi)/(-2*2**.5),-pi/2,1e-12)   # marks/pairs = A = -2/pi; (2.55) with (2.57) gives 1/A = -pi/2
near((-1j*pi)/(-1j),pi,1e-12)                                   # (2.62) with (2.64) gives 1/A = +pi
dV=1e-6;near((np.linalg.det((1+dV)*np.eye(16))**-1-1)/dV,-16,1e-3)
say('6. A = -2/pi from (2.39)/(2.67) and from (2.55)/(2.57); 1/A = +pi from (2.62)-(2.64); det(1+dV)^-1 = 1 - 16 dV, (2.31) prints +')
for ns in ([1]*16,[2]*8,[2]*3+[1]*10):
    for N in (20,31):
        m=ns+[0]*(N-len(ns));assert sum(m[i]+m[j] for i in range(N) for j in range(i))==16*(N-1)==sum(16-q for q in m)
say('   sum over pairs of (n_i+n_j) = sum over legs of (16-n_i) = 16(N-1)');print('all checks pass')
