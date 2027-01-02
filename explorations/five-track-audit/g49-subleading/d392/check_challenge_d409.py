"""Checks for CHALLENGE-D409.md. numpy/scipy/sympy/mpmath, one process, about a minute.
A surfaces at order g^0,g^1   B disc-disc loop near k^2=0   C m=0 disc with Lambda
D one-leg source terms         E finite BV model             F packet criterion
"""
import itertools, math
from collections import defaultdict
import sympy as sp, mpmath as mp, numpy as np, time
mp.mp.dps=12; t0=time.time()
def lap(x): print("   [%s %.0fs]"%(x,time.time()-t0))

# ---------------------------------------------------------------- A
# Surface of Euler number chi with n canonical closed legs costs g^(n-chi). Lambda costs 1/g.
# delta Psi(k): one surface carrying Lambda, k (outgoing) and m field legs. Each field leg ends in
# a sphere tree with r external waves and d discs, cost g^(r+d-1) (r+d=1 is a bare propagator).
def composites(order):
    out=[]
    for name,chi in (('sphere',2),('disc',1),('annulus',0)):
        for m in range(0,5):
            base=m+2-chi-1
            if name=='sphere' and m==0: continue      # unstable, Q Lambda=0
            if base>order: continue
            trees=[(r,d) for r in range(4) for d in range(4) if r+d>=1]
            for combo in itertools.combinations_with_replacement(trees,m):
                if base+sum(r+d-1 for r,d in combo)==order: out.append((name,m,combo))
    return out
print('A. composites delta Psi(k): Lambda surface, m, (waves,discs) per field leg')
for o in (0,1):
    for name,m,combo in composites(o):
        pole = name=='sphere' and m==1     # blob absorbs no momentum and hangs on one line
        print('  g^%d'%o,name,m,combo,'DIAGONAL' if pole else 'no line of momentum k')
c1=composites(1)
assert ('sphere',2,((0,1),(1,0))) in c1 and ('disc',1,((0,1),)) in c1
assert ('annulus',0,()) in c1
for N in (2,3,4): assert (1+2-1-1)+(N-1-1)==N-1    # one disc, m=1, all other waves on one tree

lap('before B')
# ---------------------------------------------------------------- B
# I(k^2)=int d^Dq/(2pi)^D e^{-q^2-(q+k)^2}/(q^2 (q+k)^2), one line to the Lambda disc, one to another disc
def I(s,D):
    f=lambda T: (4*mp.pi*T)**(-mp.mpf(D)/2)*mp.quad(lambda t: mp.e**(-s*t*(T-t)/T),[1,T/2,T-1])
    return mp.quad(f,[2,4,10,100,1000,mp.inf] if s==0 or s>1e-3 else [2,10,100,1/s,10/s,100/s,mp.inf])
I0=I(0,10); exact=(4*mp.pi)**-5*(mp.mpf(1)/(3*2**3)-mp.mpf(2)/(4*2**4))
assert abs(I0/exact-1)<1e-8
for s in (1e-1,1e-2,1e-3,1e-4): print('B. D=10 k^2=%g  I/I0=%.8f  k^2 I/I0=%.2e'%(s,I(s,10)/I0,s*I(s,10)/I0))
assert abs(I(1e-4,10)/I0-1)<1e-3
lap('before C')
# ---------------------------------------------------------------- C
# disc {Lambda^mu, c0^+ A}, both PCOs on Lambda so Lambda -> c dX^mu; A=c cbar e.psi psibar e^{ikX} transverse, at i
z,a,b,h=sp.symbols('z a b h'); i=sp.I
ccc=lambda x,u,v:(x-u)*(x-v)*(u-v)
dX=(1/(z-a)-1/(z-b))                                # image charge, Dirichlet, times -(alpha'/2) i k^mu
G=sp.simplify((ccc(z,a,b)*dX).subs({a:i,b:-i})); print('C. <c dX(z) c cbar V(i)> ~',G)
assert sp.diff(G,z)==0 and G!=0
u=sp.symbols('u')
plus=sp.diff(ccc(u,a,b),u).subs(u,a)+sp.diff(ccc(u,a,b),u).subs(u,b)
assert sp.simplify(plus)==0                         # moving Lambda alone gives nothing
rc,ro=sp.symbols('rc ro',positive=True)
w0=(rc**(2*h)-ro**(2*h))/(2*h)                      # int rho^(2h) dlog rho: only A's radius contributes
assert sp.simplify(sp.limit(w0,h,0)-sp.log(rc)+sp.log(ro))==0
print('C. w0^mu = i k^mu D tr(e) (rc^2h-ro^2h)/2h -> i k^mu D tr(e) log(rc/ro); 2h w0 = closed edge - open edge')

lap('before D')
# ---------------------------------------------------------------- D
# D1. value of a one-leg term: m=0 disc, outgoing q, sphere line (p+q)^2 to a second disc, null p
A_,B_,U=sp.symbols('A B U',positive=True)
tgt=1/(4*(A_+B_)**4)-A_/(5*(A_+B_)**5)
assert sp.simplify(sp.diff(tgt,B_)+B_/(A_+B_)**6)==0 and sp.limit(tgt,B_,sp.oo)==0
num=float(-tgt.subs({A_:1,B_:1})/(4*sp.pi)**5)
print('D. int q^mu e^{-Aq^2-B(p+q)^2}/(p+q)^2 = -p^mu (4pi)^-5 [1/4(A+B)^4 - A/5(A+B)^5]; A=B=1:',num)
def direct(p):                                      # second method: direct quadrature, small Euclidean p
    x,wx=np.polynomial.legendre.leggauss(80); l,wl=np.polynomial.legendre.leggauss(200); l=5*(l+1); wl=5*wl
    L,Xx=np.meshgrid(l,x,indexing='ij'); W=np.outer(wl,wx)
    F=L**9*(1-Xx**2)**3.5*(L*Xx-p)*np.exp(-(L*L-2*L*Xx*p+p*p)-L*L)/L**2
    return 2*math.pi**4.5/math.gamma(4.5)/(2*math.pi)**10*(W*F).sum()/p
assert abs(direct(1e-2)/num-1)<1e-3
# D2. closed fluctuation shifted by w: S=-psi K psi/2+(D+g B j).psi - j K psi
rng=np.random.default_rng(1); n=6
K=np.diag(rng.uniform(1,3,n)); K[0,0]=0.0           # mode 0: external, on shell
B=rng.normal(size=(n,n)); B=B+B.T; D=rng.normal(size=n); w=rng.normal(size=n); w1=rng.normal(size=(n,n))
j=np.zeros(n); j[0]=1.0
fl=slice(1,n); Ki=np.linalg.inv(K[fl,fl])
psi0=Ki@D[fl]; psi1=Ki@(B[fl,0])                     # order g^0 and one-leg order g fluctuation
source=w[fl]@B[fl,0]+w1[fl,0]@D[fl]                  # w0.dJ W1 + w1.dJ W0
kinetic=-(w[fl]@K[fl,fl]@psi1+w1[fl,0]@K[fl,fl]@psi0)
assert abs(source)>1e-2 and abs(source+kinetic)<1e-12 and j@K@w==0
print('D. one-leg source terms %.6f, kinetic contraction %.6f, LSZ term %.1f'%(source,kinetic,j@K@w))
K0,aa=sp.symbols('K0 aa'); assert sp.limit(K0*aa*(1/K0),K0,0)==aa   # toy: diagonal disc map moves the residue
pp=rng.normal(size=(8,10)); pp-=pp.mean(0); assert np.abs(0.37*pp.sum(0)).max()<1e-12

lap('before E')
# ---------------------------------------------------------------- E  finite BV model, exact to g^2
g,hb=sp.symbols('g hbar'); X=sp.symbols('X1:3')
mom=[(1,2),(-1,-2),(3,-1),(-3,1)]
f=sp.symbols('f1:3'); ps=sp.symbols('s1:5'); cs=sp.symbols('cs1:3')       # even: centre, closed modes, ghost antifields
O_=['c1','c2','fs1','fs2','ss1','ss2','ss3','ss4']                       # odd: ghosts, antifields
ev2odd={f[0]:'fs1',f[1]:'fs2',**{ps[m]:'ss%d'%(m+1) for m in range(4)}}  # even field, odd antifield
ghost=[('c1',cs[0]),('c2',cs[1])]                                        # odd field, even antifield
def trunc(e):
    e=sp.expand(e); return sum((e.coeff(g,n_)*g**n_ for n_ in range(3)),sp.Integer(0))
class Gr(dict):
    def __add__(s,o):
        r=Gr(s)
        for kk,v in o.items(): r[kk]=r.get(kk,0)+v
        return r.cl()
    def cl(s):
        r=Gr()
        for kk,v in s.items():
            v=trunc(v)
            if v!=0: r[kk]=v
        return r
    def sc(s,x): return Gr({kk:v*x for kk,v in s.items()}).cl()
    def __sub__(s,o): return s+o.sc(-1)
    def __mul__(s,o):
        r=defaultdict(lambda:sp.Integer(0))
        for k1,v1 in s.items():
            for k2,v2 in o.items():
                if set(k1)&set(k2): continue
                t=list(k1+k2); sg=1
                for p_ in range(len(t)):
                    for q_ in range(p_+1,len(t)):
                        if t[p_]>t[q_]: sg=-sg
                r[tuple(sorted(t))]+=sg*v1*v2
        return Gr(r).cl()
def ev(x): return Gr({():sp.sympify(x)}).cl()
def od(nm): return Gr({(O_.index(nm),):sp.Integer(1)})
def de(F_,x): return Gr({kk:sp.diff(v,x) for kk,v in F_.items()}).cl()
def dl(F_,nm):
    n_=O_.index(nm); return Gr({kk[:kk.index(n_)]+kk[kk.index(n_)+1:]:v*(-1)**kk.index(n_) for kk,v in F_.items() if n_ in kk}).cl()
def dr(F_,nm):
    n_=O_.index(nm); return Gr({kk[:kk.index(n_)]+kk[kk.index(n_)+1:]:v*(-1)**(len(kk)-1-kk.index(n_)) for kk,v in F_.items() if n_ in kk}).cl()
def br(F_,H):
    r=Gr()
    for x,nm in ev2odd.items(): r=r+de(F_,x)*dl(H,nm)-dr(F_,nm)*de(H,x)
    for nm,x in ghost: r=r+dr(F_,nm)*de(H,x)-de(F_,x)*dl(H,nm)
    return r
def Del(F_):                                                              # (-)^field d_l/dfield d_l/dantifield
    r=Gr()
    for x,nm in ev2odd.items(): r=r+de(dl(F_,nm),x)
    for nm,x in ghost: r=r-dl(de(F_,x),nm)
    return r
def zero(F_): return all(sp.expand(sp.powsimp(sp.expand(v)))==0 for v in F_.values())
c=[od('c1'),od('c2')]; fs=[od('fs1'),od('fs2')]; ss=[od('ss%d'%m) for m in range(1,5)]
e=[sp.exp(sp.I*sum(mom[m][mu]*f[mu] for mu in range(2))) for m in range(4)]
S0=ev(sum([2,3,-1,5][m]*ps[m]*e[m] for m in range(4))-ps[0]*ps[1]-2*ps[2]*ps[3])
for mu in range(2):
    S0=S0+fs[mu]*c[mu]
    for m in range(4): S0=S0+(ss[m]*c[mu]).sc(-sp.I*mom[m][mu]*ps[m])
def s_(S_,F_): return br(S_,F_)+Del(F_).sc(hb)
assert zero(br(S0,S0).sc(sp.Rational(1,2))+Del(S0).sc(hb))
# scheme change: canonical flow with an odd generator of ghost number -1 moving open AND closed fields
R=(fs[0]*ev(ps[0]*ps[1])+ss[1]*ev(ps[0]*f[1]+3)+ss[0]*ev(ps[2]*ps[1])+(ev(cs[0])*c[1]).sc(ps[3]))
S1=s_(S0,R); S2=br(S1,R); S=S0+S1.sc(g)+S2.sc(g**2/2)
assert zero(br(S,S).sc(sp.Rational(1,2))+Del(S).sc(hb)); print('E. QME holds to g^2; monomials in S:',sum(len(sp.Add.make_args(sp.expand(v))) for v in S.values()))
C=[Gr(),Gr()]
for mu in range(2):
    for m in range(4): C[mu]=C[mu]+ss[m]*ev(-sp.I*mom[m][mu]*ps[m])
phX=[sp.I*sum(mom[m][mu]*X[mu] for mu in range(2)) for m in range(4)]
rot={ps[m]:ps[m]*sp.exp(phX[m]) for m in range(4)}
def SX(F_):                                                               # psi->R psi, psi*->R^-1 psi*
    r=Gr()
    for kk,v in F_.items():
        v=v.subs(rot,simultaneous=True)
        for n_ in kk:
            if O_[n_].startswith('ss'): v=v*sp.exp(-phX[int(O_[n_][2])-1])
        r[kk]=v
    return r.cl()
at0=lambda F_: Gr({kk:v.subs({X[0]:0,X[1]:0}) for kk,v in F_.items()}).cl()
S_X=SX(S); bm=[ev(cs[0]),ev(cs[1])]; F=[s_(S,x) for x in bm]
sgn=[sg for sg in (1,-1) if all(zero(at0(de(S_X,X[mu]))-s_(S,C[mu]).sc(sg)) for mu in range(2))]
assert len(sgn)==1 and zero(br(C[0],C[1]))
for mu in range(2): assert zero(Del(C[mu])) and zero(br(C[mu],bm[0])) and zero(br(C[mu],bm[1])) and zero(s_(S,F[mu]))
print('E. d_mu S = %+d s C_mu with my C; Delta C=0, (C,b)=0, (C,C)=0, sF=0'%sgn[0])
C=[x.sc(sgn[0]) for x in C]
dF=[[at0(de(s_(S_X,bm[nu]),X[mu])) for nu in range(2)] for mu in range(2)]
for mu in range(2):
    for nu in range(2): assert zero(dF[mu][nu]+br(C[mu],F[nu]))
eps=[C[mu]-F[mu] for mu in range(2)]
K01=Gr()-dF[0][1]+dF[1][0]+br(eps[0],eps[1])
assert zero(K01-br(F[0],F[1])) and zero(K01-s_(S,br(bm[0],F[1]))) and zero(s_(S,K01)) and not zero(K01)
closed=[nm for nm in O_[4:] if not zero(dl(K01,nm))]; assert closed
print('E. transport d_mu F_nu=-(C_mu,F_nu) and K=(F,F)=s(b,F) hold; K non-zero and moves closed modes',closed)

lap('before F')
# ---------------------------------------------------------------- F
# F1. s>5 is sharp: fhat=r^-10/log r has finite H^5 weight (1/(r log^2 r)) but infinite L^1 (1/(r log r))
x_=sp.symbols('x_',positive=True)                   # x=log r
assert sp.integrate(1/x_**2,(x_,1,sp.oo))==1 and sp.integrate(1/x_,(x_,1,sp.oo))==sp.oo
# F2. a smooth position cutoff needs only a uniform modulus of continuity at P=0
def smear(fn,Rr):
    r_,wt=np.polynomial.legendre.leggauss(400); r_=6*(r_+1); wt=6*wt
    wgt=r_**9*np.exp(-r_*r_/2); return (wt*wgt*fn(r_/Rr)).sum()/(wt*wgt).sum()
for T in (1,10,100,1000):
    fam=lambda P: np.cos(T*P)/T+1.0
    assert abs(smear(fam,1e3)-fam(0.0))<=10/1e3
print('F. Lipschitz family with H^6 norm ~T^5: joint limit still correct')
# F3. cut-off real-time exchange after smearing the channel variable: bounded uniformly in T
x=-8+(np.arange(40000)+.5)*16/40000; wx=np.full_like(x,16/40000)
vals=[abs((wx*np.exp(-(x-0.5)**2)*(1-np.exp(1j*T*x))/x).sum()) for T in (1,10,100,500)]
print('F. smeared real-time exchange, T=1,10,100,500:',[round(float(v),4) for v in vals]); assert max(vals)<8
ev_=[(wx*np.exp(-(x+2)**2)*np.expm1(-T*x)/(-x)).sum() for T in (1,5,10)]
print('F. same with Euclidean Schwinger time:',['%.1e'%v for v in ev_]); assert ev_[2]>1e8
lap('before G')
# ---------------------------------------------------------------- G  D410 follow-up
# G1. a vertex from a compact moduli integral, int_tc^T dt t^(z-1) (1+b z/(1-t)), z=q.k, in the two-tube loop
def real_vertex(kk,tc=.2,Tm=.6,cc=1.0,b_=.7):
    l_,wl=np.polynomial.legendre.leggauss(240); l_=3*(l_+1); wl=3*wl
    th,wt=np.polynomial.legendre.leggauss(120); th=(th+1)*math.pi/2; wt=wt*math.pi/2
    ta,wa=np.polynomial.legendre.leggauss(12); ta=tc+(Tm-tc)*(ta+1)/2; wa=wa*(Tm-tc)/2
    L,Th=np.meshgrid(l_,th,indexing='ij'); W=np.outer(wl,wt); zz=L*kk*np.cos(Th)
    V=sum(wa[n_]*ta[n_]**(zz-1)*(1+b_*zz/(1-ta[n_])) for n_ in range(12))
    qk=L*L+2*zz+kk*kk
    return (W*L**7*np.sin(Th)**8*V*np.exp(-cc*(L*L+qk))/qk).sum()
rv=[real_vertex(x) for x in (1e-1,3e-2,1e-2,3e-3)]; print('G. vertex with moduli integral, loop/limit:',[round(v/rv[-1],6) for v in rv])
assert abs(rv[2]/rv[3]-1)<1e-3
# exponent for any off-shell quadratic form c11 q^2+2 c12 q.k+c22 k^2: completing the square leaves only k^2
t,u_,c11,c12,c22,qk_,q2,k2=sp.symbols('t u_ c11 c12 c22 qk q2 k2')
Ttot=t+u_+c11; lhs=t*q2+u_*(q2+2*qk_+k2)+c11*q2+2*c12*qk_+c22*k2
sq=Ttot*(q2+2*(u_+c12)/Ttot*qk_+((u_+c12)/Ttot)**2*k2)
assert sp.simplify((lhs-sq)/k2-(u_+c22-(u_+c12)**2/Ttot))==0
# G3. one-label vector with the A.28 reference: l_mu is allowed, divergence i p.l=i, no group cancellation
eta=np.diag([-1.]+[1.]*9); ps_=[]
for n_ in range(7):
    v=rng.normal(size=9); ps_.append(np.r_[np.linalg.norm(v)*(-1)**n_,v])
tot=-sum(ps_); m2=tot@eta@tot; v=rng.normal(size=9); v0=np.r_[np.linalg.norm(v),v]; lam=m2/(2*tot@eta@v0); ps_+= [lam*v0,tot-lam*v0]
assert np.abs(sum(ps_)).max()<1e-10 and max(abs(x@eta@x) for x in ps_)<1e-8
ls=[]
for x in ps_:
    r_=np.r_[x[0],-x[1:]]; ls.append(r_/(x@eta@r_))
assert all(abs(x@eta@y-1)<1e-10 for x,y in zip(ps_,ls)) and np.abs(sum(ls)).max()>.05
print('G. nine-leg conserved group: sum p=0, sum l =',np.round(sum(ls)[:3],3),'... so p f(p^2) cancels, l g(p^2) does not')
# G4. translation current round the whole boundary gives p+k at every closed separation y, so no extra closed-face term
th=(np.arange(20000)+.5)*math.pi/20000-math.pi/2
for y_ in (.1,.5,.9,.999): assert abs((y_/(np.tan(th)**2+y_**2)/np.cos(th)**2).sum()*math.pi/20000-math.pi)<1e-6
# G5. D410 exact controls: Gaussian five-term sum and frozen-source mark -2 pi I1(3g)
A0,B0,a0,b0=2,3,5,7; EJ,EJ2,EJ3=A0,A0**2+1,A0**3+3*A0
five=(b0*A0*EJ,a0*B0*EJ,-b0*EJ2,b0,sp.Rational(a0*B0,2)*(A0*EJ2-EJ3)); assert sum(five)==0 and tuple(five)==(28,30,-35,7,-30)
xs=np.arange(4000)*2*math.pi/4000; assert abs((np.exp(1j*xs-.3*np.cos(xs))).sum()*2*math.pi/4000+2*math.pi*float(mp.besseli(1,.3)))<1e-10
lap('end')
print('ALL PASS')
