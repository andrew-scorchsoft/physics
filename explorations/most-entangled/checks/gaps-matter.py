"""First order, matter.  Random spherically averaged perturbations g_tt=-(1+2Phi), g_rr=1+2M, areal radius, any time
dependence (R=G=1).  Sources from the linear Einstein tensor.  Tests, exactly,
  -(dA-(2/R)dV3)/4G = K,     -(dA-(3/R^2)dV4)/4G = K - (pi/2R^2) int_D F T d^4x,   F=(R-|t|)^2-r^2,
and finds which mixtures of {A, T, V3, V4} can be held fixed.  All quantities /(4 pi)."""
import importlib.util, os
_s=importlib.util.spec_from_file_location('g',os.path.join(os.path.dirname(os.path.abspath(__file__)),'gaps-diamond.py'))
_m=importlib.util.module_from_spec(_s); _s.loader.exec_module(_m); globals().update({k:v for k,v in vars(_m).items() if not k.startswith('__')})
import random
one=P(1); random.seed(5)
def D_int(f):    # int over whole diamond of f(t,r) dr dt with |t| allowed through the pair (f_up,f_dn)
    up,dn=f; Iu=integ(up,0); Id=integ(dn,0)
    return at(integ(at(Iu,t=one-r)-at(Iu,t=P(0))+at(Id,t=P(0))-at(Id,t=r-one),4),r=one)
rows=[];rowsT=[]
def one_case(Phi,M):
    # cones: upper t=1-r+U, U'=Phi-M ; lower t=-1+r+W, W'=-(Phi-M)
    U=integ(at(Phi-M,t=one-r),4); W=-integ(at(Phi-M,t=r-one),4); e=lambda f: at(f,r=one)
    dr1=(e(U)-e(W))/2
    A=2*dr1; V3=e(integ(at(M,t=P(0))*r**2,4))+dr1; g=(Phi+M)*r**2; V4=D_int((g,g))+e(integ(r**2*(U-W),4))
    T=at(integ(at(Phi,r=P(0)),0),t=one)-at(integ(at(Phi,r=P(0)),0),t=-one)
    # Einstein tensor -> 8 pi T_ab (mixed: rho, p_r, trace)
    m=r*M; Gtt=divr(2*d(m,r),2); Grr=divr(2*d(Phi,r),1)-divr(2*M,2)
    # trace: -R1, R1 of the metric: R = -2 lap Phi +2 M_tt +4 (rM)'/r^2
    lapP=d(d(Phi,r),r)+divr(2*d(Phi,r),1); R1=-2*lapP+2*d(d(M,t),t)+2*divr(2*d(m,r),2); tr=-R1
    # K = 2pi int 4pi r^2 beta rho  -> /(4pi), rho=Gtt/8pi :  (1/4) int r^2 beta Gtt
    K=e(integ(at(Gtt,t=P(0))*r**2*(1-r**2)/2,4))/4
    F1=((one-t)**2-r**2)*r**2*tr; F2=((one+t)**2-r**2)*r**2*tr; X=D_int((F1,F2))/16   # (pi/2) F T, T=tr/8pi
    return A,V3,V4,T,K,X
def poly(o): return sum((P(QQ(random.randint(-4,4)))*t**a*r**(2*b) for a in range(5) for b in range(o,4)),P(0))
for n in range(12):
    Phi,M=poly(0),poly(1); A,V3,V4,T,K,X=one_case(Phi,M)
    assert -(A-2*V3)/4==K and -(A-3*V4)/4==K-X
    rows.append([A/2-V3,QQ(3,2)*V4-V3,T/2-V3])
tomat=lambda R: sp.Matrix([[sp.Rational(int(c.LC.numerator),int(c.LC.denominator)) if c!=0 else 0 for c in w] for w in R])
print('12 random sources: both formulas exact. Rank of (A,V4,T) relative to V3 =',tomat(rows).rank(),'(3 means only V3 itself works for all matter)')
# traceless sources: solve R1=0 inside a polynomial space
mons=[('P',t**a*r**(2*b)) for a in range(6) for b in range(4)]+[('M',t**a*r**(2*b)) for a in range(6) for b in range(1,4)]
def R1of(Phi,M):
    m=r*M; return -2*(d(d(Phi,r),r)+divr(2*d(Phi,r),1))+2*d(d(M,t),t)+4*divr(d(m,r),2)
eq={}
for i,(k,f) in enumerate(mons):
    v=R1of(f,P(0)) if k=='P' else R1of(P(0),f)
    for mo,co in v.terms(): eq.setdefault(mo,[0]*len(mons))[i]=sp.Rational(int(co.numerator),int(co.denominator))
ns=sp.Matrix(list(eq.values())).nullspace(); print('traceless solutions in the space:',len(ns))
for w in ns:
    c=[P(QQ(int(x.p),int(x.q))) for x in w]; Phi=sum((c[i]*f for i,(k,f) in enumerate(mons) if k=='P'),P(0)); M=sum((c[i]*f for i,(k,f) in enumerate(mons) if k=='M'),P(0))
    A,V3,V4,T,K,X=one_case(Phi,M); assert X==0 and -(A-3*V4)/4==K and 3*V4==2*V3
    rowsT.append([A/2-V3,QQ(3,2)*V4-V3,T/2-V3])
print('traceless: V4 rule gives K exactly for all of them; V4-V3 column zero:',all(w[1]==0 for w in rowsT),'; rank =',tomat(rowsT).rank(),'(2 means only V3 and V4 work)')
