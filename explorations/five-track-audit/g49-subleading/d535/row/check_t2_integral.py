"""Four-open transgression T2 of [D,Y,W,Wbar] and [Y,D,W,Wbar] in the common D461/D469 chart.
 T2 = V(p,q,y) dlog(a_D/(w-d)) + W(p,q,y) dy  in the frame D=0,W=1,Wbar=oo, with V,W D469's rational functions.
Word1 and word2 are the two halves y>0 (D,Y,W) and y<0 (Y,D,W) of the same oriented chain on the D(-1) edge."""
import mpmath as m, numpy as np, sys
from numpy.polynomial.legendre import leggauss
def V4(p,q,x):
    N=-p**3*q**2+p**3*q*x**2+p**3*q*x-p**3*x**2-p**2*q**3-2*p**2*q**2*x**2+4*p**2*q**2*x+2*p**2*q**2-2*p**2*q*x**2-3*p**2*q*x+2*p**2*x**2+p*q**3*x**2+p*q**3*x-2*p*q**2*x**2-3*p*q**2*x+2*p*q*x**3+2*p*q*x**2-p*x**3-q**3*x**2+2*q**2*x**2-q*x**3
    return -N/(4*p*q*x*(p-q)**2*(x-1))
def W4(p,q,x): return (p-x)**2*(q-x)**2*(p+q-2)/(4*p*q*x*x*(p-q)**2*(x-1)**2)
def fixture():
    from check_faces import T2
    c=m.mpc; n=m.mpf(10)**40
    for y,p,q in ((c('.6','.1'),c('-1.5','.8'),c('2.1','1.4')),(c('-.7','.2'),c('.4','1.1'),c('-3','.3'))):
        P=dict(X=c(1),D=c(0),Y=y,N=n)
        v=T2(P,dict(L=1),p,q); w=T2(P,dict(Y=1),p,q)
        print('T2/(V,W)*n^k', m.nstr(v*n**0/V4(p,q,y),15), m.nstr(w/W4(p,q,y),15))
        yield v/V4(p,q,y), w/W4(p,q,y)
class J:
    def __init__(s,v,d=0): s.v=v;s.d=d
    def o(s,x): return x if isinstance(x,J) else J(x)
    def __add__(s,x): x=s.o(x);return J(s.v+x.v,s.d+x.d)
    __radd__=__add__
    def __neg__(s): return J(-s.v,-s.d)
    def __sub__(s,x): return s+(-s.o(x))
    def __rsub__(s,x): return s.o(x)-s
    def __mul__(s,x): x=s.o(x);return J(s.v*x.v,s.d*x.v+s.v*x.d)
    __rmul__=__mul__
    def __truediv__(s,x): x=s.o(x);return J(s.v/x.v,(s.d*x.v-s.v*x.d)/x.v**2)
    def __rtruediv__(s,x): return s.o(x)/s
def chart(al,part,v):
    """positions (0,t), radii (a0,a1), PCO pairs"""
    r0=1/(4*al*al);t0=4*r0/(1+r0)**2;R=(1+r0)/(al*(1-r0))
    if part=='C':
        t=J(v,1.);pairs=[];ps=[J(-1.),J(2.)];y=t
        orb=[]
        for k in range(4):
            z=1-t if k%2 else t; q=[J(-1.),J(2.)]
            for _ in range(k): q=[1-z/u for u in q]; z=1-z
            orb.append(q)
        return t,R*t,R*t*(1-t),orb
    r=J(v,1.);tl=4*r/((1+r)*(1+r))
    T=lambda u:1-(1-r)/((1+r)*u); TG=lambda u:4*r/((1+r)*(r*u-u+r+1))
    aL0=4*r/(al*(1-r*r)); aL1=4*r*(1-r)/(al*(1+r)*(1+r)*(1+r)); aL2=(1-r)/(al*(1+r))
    orb=[[T(p),TG(q)] for p in (.5,2.,-1.) for q in (.5,2.,-1.)]
    if part=='L': return tl,aL0,aL1,orb
    # right neck: M(v)=1-tl/v, legs (1,2,3,0): position tl->0, 1->1-tl ; radii scale by M'
    return 1-tl,aL1/tl,aL2*tl,[[1-tl/a for a in o] for o in orb]
def dens(al,part,v,word):
    t,a0,a1,orb=chart(al,part,v); s=0;vv=0
    for p,q in orb:
        if word==1: y,a=t,a0; P,Q=p,q
        else: y=-t/(1-t); a=a1/(1-t); P,Q=(p-t)/(1-t),(q-t)/(1-t)
        V=V4(P.v,Q.v,y.v); vv+=V; s+=V*a.d/a.v+W4(P.v,Q.v,y.v)*y.d
    return s/len(orb),vv/len(orb)
def gl(f,lo,hi,n=60):
    g,w=leggauss(n);x=(lo+hi)/2+(hi-lo)/2*g;return sum(wi*f(xi) for wi,xi in zip(w,x))*(hi-lo)/2
def integral(al,word,n=60,eps=None):
    """left neck carries the same pole c/r in both words: return (finite part, c). Orientation: t increasing."""
    r0=1/(4*al*al);t0=4*r0/(1+r0)**2
    c=dens(al,'L',1e-7*r0,word)[0]*1e-7*r0; c=round(c*16)/16
    L=gl(lambda r:dens(al,'L',r,word)[0]-c/r,0,r0,n); C=gl(lambda t:dens(al,'C',t,word)[0],t0,1-t0,n)
    Rr=gl(lambda r:dens(al,'R',r,word)[0],0,r0,n)
    return L+C-Rr,c,(L,C,-Rr)
if __name__=='__main__':
    rat=list(fixture()); assert all(abs(abs(x)-1)<1e-12 for y in rat for x in y), rat
    for al,Pex in ((3,-.688173205561765),(5,-1.72605185772157),(8,-4.01258692530751)):
        r0=1/(4*al*al)
        I1,c1,_=integral(al,1);I2,c2,_=integral(al,2);I1b,_,_=integral(al,1,40)
        # log bookkeeping: int dlog a_D over the word1 chain = -log(q_c) + 2 log alpha ; r=q/(4a^2)
        l=np.log(al); ch=I1-I2
        print(f'alpha={al}: word1 {I1:.10f} word2 {I2:.10f} poles {c1},{c2}  chain {ch:.11f}  chain/P {ch/Pex:.10f}')
        assert c1==c2==-.125 and abs(I1-I1b)<1e-5*abs(I1)          # equal Y/C poles: cancel in the chain
        assert abs(I1+4*Pex+l/4)<2e-8*abs(I1) and abs(I2-4*Pex+l/4)<2e-8*abs(I2)   # each word -+4P - log(alpha)/4
        assert abs(ch+8*Pex)<2e-8*abs(ch)
    print('oriented chain = -8 P(alpha); the log(alpha) and pole terms cancel between the words: PASS')
