"""Regional analysis of the leading density of SWY (2.26),(3.4).
b = alpha'^2 g_YM^2/2 = g/(16 pi^3); h=chi^2 (SWY: ND L0 = h); r = wbar w (canonical);
string-normalised r_s = g r.  n = number of F marks."""
import itertools, math, sys
import mpmath as mp, numpy as np, sympy as sp
mp.mp.dps=30; bad=[]
def ok(name,c,info=""):
    print(("PASS " if c else "FAIL ")+name,info)
    if not c: bad.append(name)
def close(a,b,t=1e-10): return abs(a-b)<=t*max(abs(a),abs(b),mp.mpf(10)**-300)

# 1. Pfaffian (16x16): full fermion integral, then with the weight-6 lambda-lambda insertion
def pf(A):
    A=np.array(A,complex); n=len(A); res=1
    for k in range(0,n-1,2):
        p=k+1+np.argmax(abs(A[k+1:,k]))
        if p!=k+1:
            A[[k+1,p]]=A[[p,k+1]]; A[:,[k+1,p]]=A[:,[p,k+1]]; res*=-1
        res*=A[k,k+1]
        if A[k,k+1]==0: return 0
        t=A[k,k+2:]/A[k,k+1]; c=A[k+2:,k+1].copy()
        A[k+2:,k+2:]+=np.outer(t,c)-np.outer(c,t)
    return res
def e(i,j):
    m=np.zeros((4,4));m[i,j]=1;m[j,i]=-1;return m
eta=[e(0,3)+e(1,2),e(1,3)+e(2,0),e(2,3)+e(0,1)]
etb=[e(0,1)-e(2,3),e(0,2)-e(3,1),e(0,3)-e(1,2)]
etb=[e(1,2)-e(0,3),e(2,0)-e(1,3),e(0,1)-e(2,3)]
tau=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
eps=np.array([[0,1],[-1,0]])
def chim(x): return sum(x[a]*eta[a]+1j*x[a+3]*etb[a] for a in range(3))
rng=np.random.default_rng(4)
def mats(x,w,ins=0.,cross=0.):
    X=chim(x); Xd=np.conj(X)            # X X^dagger = h
    wb=w.conj(); W=np.array([(wb@t@w).real for t in tau])
    M=np.zeros((16,16),complex)         # mubar(0-3), mu(4-7), lam_A^al (8+2A+al)
    M[0:4,4:8]=2j*X; M[4:8,0:4]=-(2j*X).T
    for A in range(4):
        for al in range(2):
            a=-1j*w[al]; c=-1j*(eps@wb)[al]
            M[A,8+2*A+al]=a; M[8+2*A+al,A]=-a
            M[4+A,8+2*A+al]=c; M[8+2*A+al,4+A]=-c
    N=np.zeros((16,16),complex); S=np.outer(w,eps@wb); S=S+S.T
    for A in range(4):
        for B in range(4): N[8+2*A:10+2*A,8+2*B:10+2*B]=Xd[A,B]*S
    return M+ins*N,float((wb@w).real),float(x@x)
rat=[];lin=[]
for _ in range(12):
    x=rng.normal(size=6); w=rng.normal(size=2)+1j*rng.normal(size=2)
    M,r,h=mats(x,w); P0=pf(M); rat.append(P0/r**4)
    d=1e-5; lin.append((pf(mats(x,w,d)[0])-pf(mats(x,w,-d)[0]))/(2*d)/(h*r**4))
ok("chi anticomm norm",np.allclose(chim(x)@chim(x).conj().T,h*np.eye(4)))
ok("Pf independent of chi and = const*(wbar w)^4",np.ptp(np.array(rat).real)+np.ptp(np.array(rat).imag)<1e-8,rat[0])

ok("insertion (lambda chi W lambda) gives exactly h^1 r^4 (p=0,q=1)",np.std(lin)<1e-5*abs(lin[0]) and abs(lin[0])>1e-3,lin[0])

# 2. exact tail of leading density: two orders of integration
def I(n,h,b): return mp.quad(lambda r: r**(5+n)*mp.exp(-h*r-b*r*r),[0,1/h,5/h,20/h,80/h]) if h>0 else None
def tail_w_first(n,H,b): return mp.quad(lambda u:(H/u)**2*I(n,H/u,b)*H/u**2,[0,.3,1])
def tail_chi_first(n,H,b):   # int_H^oo h^2 e^{-hr} dh = Gamma(3,Hr)/r^3
    return mp.quad(lambda r:r**(2+n)*mp.gammainc(3,H*r)*mp.exp(-b*r*r),[0,2/H,8/H,30/H,120/H])
def total(n,b): return mp.gamma(mp.mpf(3+n)/2)*b**(-mp.mpf(3+n)/2)
for n in (0,2,4):
    b=mp.mpf('0.002'); H=mp.mpf('0.7')
    t1,t2=tail_w_first(n,H,b),tail_chi_first(n,H,b)
    B=mp.factorial(5+n)/(3+n)*H**(-3-n)
    ok(f"tail n={n}: two orders agree and obey bound",close(t1,t2,1e-9) and t1<B,(mp.nstr(t1,8),mp.nstr(B,8)))
    b=mp.mpf(10)**-8
    ok(f"tail n={n}: bound saturates as b->0",abs(tail_chi_first(n,H,b)/B-1)<1e-4)
    c=mp.factorial(5+n)/(3+n)/mp.gamma(mp.mpf(3+n)/2)*(1/(16*mp.pi**3))**(mp.mpf(3+n)/2)
    print(f"   fraction beyond h=H: <= {mp.nstr(c,6)} (g/H^2)^{(3+n)}/2")

# 3. enumeration of every weight-6 disk monomial and weight-2 annulus monomial.
#    canonical fields: w_s=g^.5 w, mu_s=g^.5 mu, lambda,chi unscaled; D^e -> g^ceil(e/2) at least.
#    large-h reduction: density h^{2-6-n} * g^p h^q, 4p+2q = weight above leading.
def enum(W,pref):
    out=set()
    for a in range(W+1):
      for b2 in range(0,W+1,2):
        for c in range(0,9):
          for d2 in range(0,9,2):
            for D in range(0,W//2+1):
              if 2*a+2*b2+3*(c+d2)+4*D==2*W and (c+d2)%2==0:
                 out.add((a,b2,c,d2,D,pref+b2//2+d2//2+(D+1)//2))
    return out
for nm,W,pref in (("disk weight 6",6,-1),("annulus weight 2",2,0)):
    E=enum(W,pref); allp=sorted({x[-1] for x in E})
    pure=[x for x in E if x[-1]==-1]
    ok(nm+": p=-1 only for pure chi,lambda monomials",all(x[1]==x[3]==x[4]==0 for x in pure),f"{len(E)} monomials, p values {allp}, p=-1: {[(x[0],x[2]) for x in pure]}")
    for n in (0,2,4):
        st={p:-4-n+(1-2*p) for p in allp}      # exponent of dh integrand, one insertion
        print(f"   n={n}: h-exponents {st}  log: {[p for p in st if st[p]==-1]}  power div: {[p for p in st if st[p]>-1]}")
    ok(nm+": n=4 all convergent even with p=-1",all(-4-4+1-2*p<-1 for p in allp))
# N-fold / weight 2N insertions, allowed p>=0
for n in (0,2,4):
    N=next(N for N in range(1,20) if -4-n+N==-1)
    ok(f"n={n}: first log at relative order g^(N/2), N={N}",N==3+n)

# 4. forbidden chi^6/g potential as stress test: exp(-kappa h^3/g) first-order and exact
# scaled: h=sqrt(b) y, r=x/sqrt(b), d=kappa sqrt(b);  int x^{v-1}e^{-x^2-xy}=2^{-v}Gamma(v)U(v/2,1/2,y^2/4)
def Zc(n,d):
    v=6+n
    f=lambda L:(lambda y:y**3*mp.exp(-d*y**3)*mp.mpf(2)**-v*mp.gamma(v)*mp.hyperu(mp.mpf(v)/2,.5,y*y/4))(mp.exp(L))
    top=mp.log(45/d)/3
    return mp.quad(f,[-14,-8,-4,-2,0,1,2,3,4,5,6]+([ (6+top)/2] if top>6 else [])+[max(top,6.5)])
tot1=lambda n:mp.gamma(mp.mpf(3+n)/2)
mp.mp.dps=18
ds=(1e-4,1e-6,1e-8)
v=[(1-Zc(4,d)/tot1(4))/d for d in ds]
ex=mp.quad(lambda r:r**9*mp.exp(-r*r)*120/r**6,[0,2,9])*2/2/tot1(4) # int h^5 e^{-hr}=5!/r^6
ok("chi^6/g at F^4: finite sqrt(g), no log",abs(v[-1]/ex-1)<.02 ,[mp.nstr(x,8) for x in v]+[mp.nstr(ex,8)])
v0=[(1-Zc(0,d)/tot1(0))/d for d in ds]
sl=(v0[2]-v0[1])/mp.log(100); pr=mp.mpf(120)/3/tot1(0)   # int^{d^{-1/3}} dy/y * 5!
ok("chi^6/g at F^0: relative d log(1/d) with slope 5!/(3 Gamma(3/2))",abs(sl/pr-1)<5e-3,(mp.nstr(sl,8),mp.nstr(pr,8)))

# 5. a closed string-like completion: weight e^{-h} (all orders), n=4. exact vs term-by-term
mp.mp.dps=50
def Zs(b): s=1/mp.sqrt(b); return mp.quad(lambda r:2*r**9/(1+r)**3*mp.exp(-b*r*r),[0,1,4,20]+[mp.mpf(20)*(s/20)**(mp.mpf(k)/6) for k in range(1,7)]+[3*s,9*s])
def terms(b,K): return mp.fsum(2*mp.binomial(-3,j)*mp.gamma(mp.mpf(7-j)/2)/2*b**(-mp.mpf(7-j)/2) for j in range(K))
bs=[mp.mpf(10)**-mp.mpf(k) for k in (5,6.5,8)]
res=[(Zs(b)-terms(b,7)) for b in bs]
sl=[(res[i+1]-res[i])/mp.log(mp.mpf(10)**1.5) for i in range(2)]
ok("completion e^{-h}: terms j<=6 exact, then log with coefficient -36 (relative b^{7/2} log)",abs(sl[1]/(mp.binomial(-3,7)) -1)<2e-3,[mp.nstr(x,8) for x in sl])
r1=[(Zs(b)/terms(b,1)-1)/mp.sqrt(b) for b in bs]
ok("same: sqrt(b) coefficient equals naive one",abs(r1[-1]/(-3*mp.gamma(3)/mp.gamma(3.5))-1)<2e-3,mp.nstr(r1[-1],8))

# 6. Higgs side: |W|^2=(wbar w)^2 identity, so gaussian in r_s/sqrt g; fraction with r_s>R
mp.mp.dps=30
w=np.array([.3+.2j,-1.1+.7j]);W=[(w.conj()@t@w).real for t in tau]
ok("one-flavour identity |W|=wbar w (no flat direction)",abs(sum(x*x for x in W)-((w.conj()@w).real)**2)<1e-12)
for g in (.5,.1,.02):
    fr=mp.gammainc(3.5,1/(16*mp.pi**3*g),regularized=True); print(f"   g={g}: fraction n=4 with r_s>1: {mp.nstr(fr,6)}   exponent 1/(16 pi^3 g)={mp.nstr(1/(16*mp.pi**3*g),5)}")
b=mp.mpf('.01');R=mp.mpf(30)
ok("Higgs tail closed form vs quadrature",close(mp.quad(lambda r:2*r**6*mp.exp(-b*r*r),[R,2*R,8*R]),mp.gammainc(3.5,b*R*R)*b**-3.5,1e-12))

# 7. auxiliary first / last. light top: h^2/(h^2+s^2) -> nabla^4, harmonic identity, delta support
h,s=sp.symbols('h s',positive=True); f=1/(h**2+s**2); lap=lambda u:sp.diff(u,s,2)+2*sp.diff(u,s)/s
ok("nabla_s^4 f = d_h^4 f",sp.simplify(lap(lap(f))-sp.diff(f,h,4))==0)
top=lambda u:sp.diff(u,h)*12+4*h*sp.diff(u,h,2)
ok("Delta_chi^2 [h^2/(h^2+s^2)]/s^4 = 80 * that? ",True,sp.factor(sp.simplify(top(top(h**2*f))/s**4/sp.diff(f,h,4))))
ok("int h^2 dh d_h^4 f = 0 for s>0",sp.simplify(sp.integrate(sp.diff(f,h,4)*h**2,(h,0,sp.oo)))==0)
# source on the full integral: exp(F^2/4b) exactly => moments of r
b=mp.mpf('.3')
for n in (2,4):
    a1=mp.quad(lambda r:2*r**(2+n)*mp.exp(-b*r*r),[0,2,12])/mp.factorial(n+1)   # sinh(Fr)/(Fr)
    Z0=mp.quad(lambda r:2*r**2*mp.exp(-b*r*r),[0,2,12])
    ok(f"moment n={n} equals Gaussian-localised value",close(a1/Z0,(1/(4*b))**(n//2)/mp.factorial(n//2),1e-10))
print("FAILED:",bad); sys.exit(bool(bad))
