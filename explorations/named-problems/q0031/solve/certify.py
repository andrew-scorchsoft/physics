"""Rigorous count of zeros of G = sqrt6*g in the plane cut along Z<=0, both lips included. Balls: python-flint arb.
Proof steps (see REPORT.md): (A) |Z|<=r^2: |G/(-sqrt6 Z)-1|<1.  (B) |Z|>=R^2: |G-alpha|<|alpha|.
(C) on the upper lip Z=-y^2+i0, r<=y<=R: chain of discs/rectangles none containing 0, summing the argument change."""
import sys
from flint import arb,acb,ctx,fmpq
from fractions import Fraction as Q
from family import solve
ctx.prec=400
q=lambda x: arb(fmpq(Q(x).numerator,Q(x).denominator))
pi=arb.pi(); C=pi/24; s6=arb(6).sqrt(); lC=C.log()
KM=400
class Op:
    def __init__(s,b,a):
        s.b=[q(x) for x in b]; s.a=q(a); s.L=len(b)-1; f=arb(1); s.fac=[]
        for n in range(s.L+1):
            s.fac.append(f); f=f*(n+1)
        s.lam=[]; s.mu=[]; s.env=[]          # G = -sqrt6 Z + sum_{k>=2} Z^k (lam_k lnZ + mu_k)
        kf=arb(1)
        for k in range(KM):
            if k: kf=kf*k*(k+1)              # k!(k+1)!
            m=arb(k+2)/2; cm=(-m*lC).exp(); M=arb(0);E=arb(0);Lg=arb(0)
            for n in range(s.L+1):
                w=s.b[n]/s.fac[n]*(m+n).gamma(); M+=w; E+=abs(w); Lg+=w*((m+n).digamma()-lC)
            M=M*cm/4; Lg=Lg*cm/16; E=E*cm/4
            pre=2*pi/kf/arb(4)**k
            s.lam.append(pre*M/2); s.mu.append(pre*(Lg-M*(arb(2).log()+(arb(k+1).digamma()+arb(k+2).digamma())/2)))
            s.env.append(pre*E)
        # exact cancellations, checked numerically by the balls and exactly in family.py
        assert s.lam[0].contains(0) and s.lam[1].contains(0) and (s.a+s.mu[0]).contains(0) and (s.mu[1]+s6).contains(0)
        s.lam[0]=s.lam[1]=arb(0)
        # I_p=int s^p|F| ds <= sqrt( pi/2 * int F^2 s^{2p}(1+s^2) ds )   (Cauchy-Schwarz)
        def F2(p):   # int F^2 s^p ds
            m=arb(p+1)/4; t=arb(0)
            for i in range(s.L+1):
                for j in range(s.L+1): t+=s.b[i]*s.b[j]/s.fac[i]/s.fac[j]*(m+i+j).gamma()*(-(m+i+j)*arb(2).log()).exp()
            return t*(-m*lC).exp()/4
        s.I={p2:(pi/2*(F2(p2)+F2(p2+2))).sqrt() for p2 in (5,3,1)}
    def terms(s,absZ):          # number of terms K and tail bound for |Z|<=absZ
        # |lam_k lnZ+mu_k| <= env_k*(|lnZ|/2+Lam_k), Lam_k=(|psi|max+|lnC|)/4+ln2+psi(k+2); ratio of successive majorants <=1/2 beyond K
        lz=(abs(arb(absZ).log())+pi+20)   # crude, >= |ln Z| on r<=|Z|<=absZ for r>=e^-20
        for K in range(8,KM-1):
            # Gamma(x+1/2)<=sqrt(x)Gamma(x); bracket grows by <=1.1 per step
            rr=arb(absZ)/4*(-lC/2).exp()*(arb(s.L)+arb(K+2)/2).sqrt()/((K+1)*(K+2))*arb("1.1")
            if rr<arb("0.5"):
                T=s.env[K]*arb(absZ)**K*(lz/2+(arb(s.L+K+2).log()+3)/4+1+arb(K+3).log())*2
                if T<arb(10)**-60: return K,T.upper()
        raise ValueError
    def lip(s,u):               # value on upper lip, Z=-u+i0, u an arb (exact or ball)
        K,T=s.terms(u.upper()); lz=acb(u.log(),pi); z=-u; r=acb(0)
        for k in range(K,1,-1): r=(r+(lz*s.lam[k]+s.mu[k]))*z
        r=r*z-s6*z              # sum_{k=2}^K Z^k(...) by Horner: (..)*z gives Z^{k-1}; one more factor
        e=arb(0,T); return r+acb(e,e)
    def slope(s,y):             # |dG/dy| <= this for every y' >= y ; uses |H_2(x)|^2<=(2/pi x)(1+3/x^2+9/x^4)
        r3=arb(3).sqrt(); return 2*pi**2/y*(2/(pi*y)).sqrt()*(s.I[5]+r3/y*s.I[3]+3/y**2*s.I[1])
    def supF(s,theta):          # sup of |F| on the ray arg s=-theta : V=t e^{-4i theta}
        e=(acb(0,-1)*4*theta).exp(); best=arb(0); T=arb(80); N=16000
        co=[s.b[n]/s.fac[n] for n in range(s.L+1)]
        for i in range(N):
            t=arb(T*(2*i+1)/(2*N)).mid()+arb(0,(T/(2*N)*arb('1.001')).upper()); v=e*t; p=acb(0)
            for c in reversed(co): p=p*v+c
            m=abs(p*(-v).exp()).upper()
            if m>best: best=arb(m)
        # t>80: sum|co| t^n e^{-t cos4theta} is decreasing (cos4theta*80>L)
        c=e.real; assert c*80>s.L+1
        assert sum((abs(x)*T**n for n,x in enumerate(co)),arb(0))*(-T*c).exp()<best
        return best
def certify(b,a,r=Q(1,2),verbose=True):
    ctx.prec=400; O=Op(b,a); r=q(r)
    # (A)
    r2=(r*r).upper(); K,T=O.terms(arb(1)); S=arb(0)
    # |Z|^{k-1}(|ln|Z||+pi) increasing in |Z| on (0,1/e^..): bound |ln Z||Z|^{1/2}: x^{1/2}|ln x|<=2/e
    for k in range(2,KM): 
        if k<=K: S+=abs(O.lam[k])*(pi*r2**(k-1)+2/arb(1).exp()*r2**(k-2)*r2.sqrt())+abs(O.mu[k])*r2**(k-1)
    S=S+T/r2; okA=bool(S/s6<1)
    # (B)
    th=pi/14; Fm=O.supF(th); ctx.prec=400
    R2=(8*pi*Fm/(th.sin()**3*abs(O.a))).sqrt()*arb("1.01"); R=int(float(R2.sqrt().upper()))+1
    okB=bool(8*pi*Fm/(th.sin()**3*arb(R)**4)<abs(O.a))
    if verbose: print("A: |G/(-sqrt6 Z)-1| <=",(S/s6).str(5),okA," B: sup|F|<=",Fm.str(5),"R=",R,"|G-alpha|/|alpha|<=",(8*pi*Fm/(th.sin()**3*arb(R)**4)/abs(O.a)).str(5),okB)
    assert okA and okB
    # (C)
    arg=arb(0); n=0; y=r.mid() if r.rad()==0 else r; prev=O.lip(y*y); p0=prev; mn=None; im=[]
    while y<R:
        g=prev; done=False
        # try ball arithmetic first for small y, else centred disc with slope bound
        if y<3:
            h=arb(1)/64
            while True:
                mid=(y+h/2).mid(); box=O.lip((mid+arb(0,(h/2).upper())*arb("1.0000001"))**2)
                if not box.contains(0): break
                h=h/2; assert h>arb(2)**-40
            y1=(y+h).mid(); assert (mid+arb(0,(h/2).upper())*arb("1.0000001")).contains(y1)
        else:
            Ls=O.slope(y); h=(abs(g).lower()/Ls*arb("0.7")).mid(); h=arb(fmpq(int(float(h)*2**40),2**40)); assert h>0
            assert Ls*h<abs(g)
            y1=(y+h).mid()
        g1=O.lip(y1*y1); d=(g1/g).log().imag; arg+=d; prev=g1; y=y1; n+=1
        lo=abs(g1)/s6/(y1*y1 if y1<1 else arb(1)); mn=lo if mn is None or lo<mn else mn
    # closed contour: upper lip outward->inward etc. By conjugate symmetry 2 pi N = 2*(-arg_lip) - (small circle) + (big circle)
    end=(prev/acb(O.a)).log().imag           # arg of G(R)/alpha, |.|<pi/2 : closes up along big arc
    start=(p0/acb(s6*r*r)).log().imag        # arg of G(r)/(-sqrt6 Z) at Z=-r^2
    # phase of G along arc from Z=-y^2+i0 (arg pi) round to positive axis: big arc: -end ; small arc: G=-sqrt6 Z*(1+..)
    tot=(-2*arg+2*end-2*start-2*pi)/(2*pi)+0  # see REPORT: N
    if verbose: print("C: steps",n,"arg change on lip /pi",(arg/pi).str(12),"min |g|/min(y^2,1) at nodes",mn.str(6)); print("N =",tot.str(10))
    ns=[k for k in range(-20,20) if tot.contains(k)] if tot.rad()<0.1 else []
    assert len(ns)==1; return ns[0]
if __name__=="__main__":
    # independent check of the series evaluation: tanh-sinh quadrature of the defining integral
    from mpmath import mp,mpc,mpf,quad,besselk,exp,sqrt,pi as mpi,factorial
    mp.dps=30
    def direct(Z,b,a):
        c=mpi/24; k=sqrt(Z); f=lambda s:s*s*exp(-c*s**4)*sum(mpf(x.numerator)/x.denominator*(c*s**4)**n/factorial(n) for n,x in enumerate(b))*besselk(1,k*s)
        return mpf(a.numerator)/a.denominator+4*mpi/k*quad(f,[0,.5,1,1.5,2,3,4,5,6])
    b,a=solve(5,{4:230,5:-80}); ctx.prec=400; O=Op(b,a)
    for u in (1,9,40): print("lip vs quadrature at Z=-%d:"%u,O.lip(arb(u)).mid().str(16),mp.nstr(direct(mpc(-u,mpf(10)**-25),b,a),16))
    b,a=solve(3,{}); print("L=3"); print("   zeros:",certify(b,a))
    b,a=solve(5,{4:230,5:-80}); print("L=5 beta",*b,"alpha",a); print("   zeros:",certify(b,a))
