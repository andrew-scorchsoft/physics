"""Second-order area of the edge at fixed V3 or V4, for one (l, parity) mode.
TT gauge, h_nn = s/r^2 Y (electric) or h_nA = (s/r) X_A (magnetic), s(r,t)Y a scalar wave.
Exact rational arithmetic on Laurent polynomials in (r,t). R = 1, G = 1."""
from fractions import Fraction as Q
import sys
class P:
    def __init__(s,d=None): s.d={k:v for k,v in (d or {}).items() if v!=0}
    def __add__(a,b):
        if not isinstance(b,P): b=P({(0,0):Q(b)})
        d=dict(a.d)
        for k,v in b.d.items(): d[k]=d.get(k,0)+v
        return P(d)
    __radd__=__add__
    def __neg__(a): return P({k:-v for k,v in a.d.items()})
    def __sub__(a,b): return a+(-b if isinstance(b,P) else -Q(b))
    def __rsub__(a,b): return (-a)+b
    def __mul__(a,b):
        if not isinstance(b,P): return P({k:v*Q(b) for k,v in a.d.items()})
        d={}
        for (i,j),v in a.d.items():
            for (k,l),w in b.d.items(): d[i+k,j+l]=d.get((i+k,j+l),0)+v*w
        return P(d)
    __rmul__=__mul__
    def rp(a,n): return P({(i+n,j):v for (i,j),v in a.d.items()})   # times r^n
    def dr(a): return P({(i-1,j):v*i for (i,j),v in a.d.items()})
    def dt(a): return P({(i,j-1):v*j for (i,j),v in a.d.items()})
    def at_t(a,T): # substitute t -> T(r)
        out=P(); 
        for (i,j),v in a.d.items():
            m=P({(i,0):v})
            for _ in range(j): m=m*T
            out=out+m
        return out
    def ir(a,lo=0):  # antiderivative in r evaluated 0..1 (t^0 only)
        t=Q(0)
        for (i,j),v in a.d.items():
            assert j==0 and i>-1,(i,j); t+=v/(i+1)
        return t
    def irT(a):  # int_0^1 dr int_0^{1-r} dt
        from math import factorial as f
        t=Q(0)
        for (i,j),v in a.d.items():
            assert i>-1; t+=v*Q(f(i)*f(j),f(i+j+2))   # beta function/(j+1)
        return t
    def from_edge(a): # r -> int_r^1 a dr'
        o={(0,0):Q(0)}
        for (i,j),v in a.d.items():
            assert j==0 and i!=-1; o[0,0]+=v/(i+1); o[i+1,0]=o.get((i+1,0),0)-v/(i+1)
        return P(o)
    def v1(a): # r=1,t=0
        return sum((v for (i,j),v in a.d.items() if j==0),Q(0))
r=P({(1,0):Q(1)}); t=P({(0,1):Q(1)}); one=P({(0,0):Q(1)})
def sol(l,f,odd=False):
    L=l*(l+1); out=P(); k=0; g=f
    while g.d:
        c=Q(1)
        for m in range(1,2*k+1+odd): c/=m
        out=out+g*P({(0,2*k+odd):c}); g=g.dr().dr()+2*g.dr().rp(-1)-L*g.rp(-2); k+=1
    return out
def comps(l,par,s):
    L=l*(l+1)
    if par=='E':
        a=s.rp(-2); b=(a.dr().rp(1)+3*a)*Q(1,L); c=(b.dr().rp(1)+3*b-a*Q(1,2))*(1/(Q(L,2)-1))
    else: a=P(); b=s.rp(-1); c=(b.dr().rp(1)+3*b)*(1/(Q(L,2)-1))
    return a,b,c
def dot(L,x,y): N=Q(L*(L-2),2); return x[0]*y[0]*Q(3,2)+2*L*x[1]*y[1]+N*x[2]*y[2]
def lap(q): return q.dr().dr()+2*q.dr().rp(-1)
def rev(p): return P({(i,j):v*(-1)**j for (i,j),v in p.d.items()})
w=(one-r*r)*Q(1,2)
phi=((one-t)*(one-t)-r*r)*Q(1,4)
def F(l,par,s,rho=Q(0),tau=Q(0)):
    """returns dict of dA|V3 and dA|V4 (angular norm int Y^2=1), before extremising over rho,tau"""
    L=l*(l+1); x=comps(l,par,s); xd=[p.dt() for p in x]; a,b,c=x; ad,bd,cd=xd
    q=dot(L,x,x); Mnn=a*a+L*b*b; p=q-Mnn
    Vr=Mnn.dr()+2*Mnn.rp(-1)-p.rp(-1); ddM=Vr.dr()+2*Vr.rp(-1)
    R4=lap(q)*Q(3,8)-q.dt().dt()*Q(3,8)-ddM*Q(1,2)
    xdd=[p_.dt() for p_ in xd]
    R3=lap(q)*Q(3,8)+dot(L,x,xdd)*Q(1,4)-ddM*Q(1,2)
    G00=(R3-dot(L,xd,xd)*Q(1,4))*Q(1,2)
    t0=lambda p_: P({k:v for k,v in p_.d.items() if k[1]==0})
    first3=(w*t0(G00)).rp(2).ir()
    # area
    trh=-a; tan=p-(L*b*b)   # tan = |h_AB|^2 only
    tan=a*a*Q(1,2)+Q(L*(L-2),2)*c*c
    A2=rho**2 + 2*rho*trh.v1()/2 + (rho*trh.dr().v1()+tau*trh.dt().v1())/2 + (trh*trh).v1()/8 - tan.v1()/4 \
       + Q(L,2)*(rho**2-tau**2)
    # h_nA d_A rho : only the electric part couples; its harmonic is grad Y
    A2+= (L*b.v1()*rho if par=='E' else 0)
    if par=='B': assert rho==0 and tau==0
    # V3 (maximal slice t = tau r^l)
    V3=-(t0(q).rp(2)).ir()/4 - Q(l,2)*tau**2 + rho**2
    V3q=V3; dA3=A2-2*V3q+first3
    # V4
    V4=rho**2; 
    for sg in (1,-1):
        y=x if sg==1 else [rev(p_) for p_ in x]; tu=sg*tau
        T=one-r; an,bn,cn=[p_.at_t(T) for p_ in y]; adn=y[0].dt().at_t(T)
        u1=an.from_edge()*Q(1,2)+(rho+tu); u1r=an*Q(-1,2)
        two=u1r*u1r+L*(u1*u1).rp(-2)+2*(an*u1r+ (L*(bn*u1).rp(-1) if par=='E' else P()))+an*an+L*bn*bn-u1*adn
        u2e=-rho*u1r.v1()
        V4+=u2e/3-(two*Q(1,2)).rp(3).ir()/3
        V4+=-dot(L,y,y).rp(2).irT()/4
    trace=2*(phi*even(R4)).rp(2).irT()
    dA4=A2-3*V4+first3+trace
    return dA3,dA4
def even(p): return P({k:v for k,v in p.d.items() if k[1]%2==0})
def K(l,par,s):
    """modular Hamiltonian with canonically normalised phi; returns K/pi * pi (rational: N^2*2pi has pi cancel)"""
    L=l*(l+1); N2=Q(L,16*(L-2)) if par=='B' else Q(1,16*L*(L-2)) # times 1/pi
    f=s.dt() if par=='B' else s.dt().dt()
    ph=f.rp(1); Pi=ph.dt(); t0=lambda p_: P({k:v for k,v in p_.d.items() if k[1]==0})
    ph,Pi=t0(ph),t0(Pi)
    return 2*N2*(w*(Pi*Pi+ph.dr()*ph.dr()+L*(ph*ph).rp(-2))*Q(1,2)).ir()
def quad(fn,vecs):
    n=len(vecs); d=[fn(v) for v in vecs]
    M=[[None]*n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i==j: M[i][i]=d[i]
            else: M[i][j]=(fn(tuple(x+y for x,y in zip(vecs[i],vecs[j])))-d[i]-d[j])/2
    return M
def analyse(l,par,odd,nn,which):
    """basis s_n from r^{l+2n}; eliminate rho,tau. returns (M_eff, tau coupling, K matrix)"""
    S=[sol(l,P({(l+2*n,0):Q(1)}),odd) for n in range(nn)]
    vec=[(s,Q(0),Q(0)) for s in S]
    KM=quad(lambda v:K(l,par,v[0]),vec)
    if par=='B': return quad(lambda v:F(l,par,*v)[which],vec),None,KM
    vec+= [(P(),Q(1),Q(0)),(P(),Q(0),Q(1))]
    M=quad(lambda v:F(l,par,*v)[which],vec)
    Mhh=[row[:nn] for row in M[:nn]]; cr=[M[i][nn] for i in range(nn)]; ct=[M[i][nn+1] for i in range(nn)]
    rr,tt,rt=M[nn][nn],M[nn+1][nn+1],M[nn][nn+1]; assert rt==0
    eff=[[Mhh[i][j]-cr[i]*cr[j]/rr-(ct[i]*ct[j]/tt if tt else 0) for j in range(nn)] for i in range(nn)]
    return eff,dict(rr=rr,tt=tt,cr=cr,ct=ct),KM
if __name__=='__main__':
    for l in (2,3,4):
      for par in 'BE':
        for odd in (0,1):
          for which in (0,1):
            nn=3; M,inf,KM=analyse(l,par,odd,nn,which)
            rat=[[str((-M[i][j]/4)/KM[i][j]) if KM[i][j] else ('0/0' if M[i][j]==0 else 'inf:%s'%(-M[i][j]/4)) for j in range(nn)] for i in range(nn)]
            print('l',l,par,'K-data' if odd else 'metric-data','V%d'%(3+which),'ratio(-dA/4)/K',rat, {k:[str(z) for z in v] if isinstance(v,list) else str(v) for k,v in inf.items()} if inf else '')
