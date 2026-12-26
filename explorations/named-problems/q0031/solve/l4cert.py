"""L=4: every member has a zero off Z=0. beta(t)=beta(0)+t*v, alpha=-4-t/64, t=beta_4 in R.
t<-256: alpha>0, and G<0 just right of 0, G->alpha at +inf: a real zero Z>0 (no computation needed).
t in [-257,-250] : branch B.  t in [-251,2000] and w=1/t in [0,1/1999]: branch A.  Each by a chain of Rouche discs."""
import sys
from flint import arb,acb,ctx,fmpq
from fractions import Fraction as Q
from family import solve
import certify as ce
from certify import Op,pi,s6
ctx.prec=300
b0,a0=solve(4,{4:0}); b1,a1=solve(4,{4:1}); v=[x-y for x,y in zip(b1,b0)]
print("v =",*v,"dalpha",a1-a0)
class P(Op):
    def __init__(s,b,a,norm):
        s6save=ce.s6
        ce.s6=arb(norm)*s6save           # D has no -sqrt6 Z term
        try: super().__init__(b,a)
        finally: ce.s6=s6save
        s.nrm=arb(norm)*s6save
        def F2(p):
            m=arb(p+1)/4; t=arb(0)
            for i in range(s.L+1):
                for j in range(s.L+1): t+=s.b[i]*s.b[j]/s.fac[i]/s.fac[j]*(m+i+j).gamma()*(-(m+i+j)*arb(2).log()).exp()
            return t*(-m*ce.lC).exp()/4
        s.I1=(pi/2*(F2(2)+F2(4))).sqrt()
    def val(s,Z):        # G, G' at a point of the open cut plane
        az=abs(Z).upper(); K,T=s.terms(az); lz=Z.log(); g=-s.nrm*Z; d=acb(-s.nrm); p=Z
        for k in range(2,K+1):
            c=lz*s.lam[k]+s.mu[k]; d+=p*(c*k+s.lam[k]); p=p*Z; g+=p*c
        e=arb(0,T.upper()); f=arb(0,(T*10*K/abs(Z)).upper()); return g+acb(e,e),d+acb(f,f)
    def M2(s,q3): return 8*pi*s.I1/q3     # sup |G''| on a disc, q3 <= |q|^3 (Re q)^3
g3=P(b0,a0,1); D=P(v,a1-a0,0)
def cover(lo,hi,Z,chart,hmax,tag):
    """chart t: f=G3+tD ; chart w: f=wG3+D. lo,hi Fractions. Walk from lo to hi."""
    x=lo; n=0; path=[]; h=hmax
    while x<hi:
        ok=False
        while not ok:
            x1=min(x+h,hi); m=(x+x1)/2; dl=(x1-x)/2; M=arb(fmpq(m.numerator,m.denominator)); dd=arb(fmpq(dl.numerator,dl.denominator))
            A,B=(arb(1),M) if chart=="t" else (M,arb(1)); O=D if chart=="t" else g3
            c=Z
            for _ in range(30):
                (p,dp),(r,dr)=g3.val(c),D.val(c); f=p*A+r*B; df=dp*A+dr*B; st=(f/df).mid(); c=(c-st).mid()
                if abs(st)<1e-12: break
            c=acb(arb(float(c.real)),arb(float(c.imag)))
            (p,dp),(r,dr)=g3.val(c),D.val(c); f=p*A+r*B; df=dp*A+dr*B; o,do=(r,dr) if chart=="t" else (p,dp)
            for rho in (arb(1),arb("0.5"),arb("0.25"),arb("0.12"),arb("0.06"),arb("0.03"),arb("0.01")):
                if not c.imag>rho: continue
                box=acb(c.real+arb(0,rho),c.imag+arb(0,rho)); qq=box.sqrt(); mr=qq.real.lower(); mq=abs(qq).lower()
                if not mr>0: continue
                q3=(arb(mr)*arb(mq))**3; m2=g3.M2(q3)*abs(A)+D.M2(q3)*abs(B); so=abs(o)+abs(do)*rho+O.M2(q3)*rho**2/2
                if abs(f)+m2*rho**2/2+dd*so<abs(df)*rho: ok=True; break
            if not ok:
                h/=2; assert h>Q(1,10**9),(tag,float(x),c)
        path.append((float(m),complex(float(c.real),float(c.imag)))); Z=c; x=x1; n+=1; h=min(h*Q(3,2),hmax).limit_denominator(10**9)
    print(tag,"covered [%s,%s] with %d discs; zero runs"%(lo,hi,n),path[0],"->",path[-1],"min Im %.3f"%min(z.imag for _,z in path)); return Z
cover(Q(-257),Q(-250),acb(-50,41.9),"t",Q(1),"branch B")
Z=cover(Q(-251),Q(2000),acb(-1.757,55.76),"t",Q(20),"branch A, chart t")
cover(Q(0),Q(1,1999),acb(-32.716,13.09),"w",Q(1,20000),"branch A, chart w=1/t")
print("t=-256: alpha",a0-256*(a1-a0))
