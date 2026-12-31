#!/usr/bin/env python3
"""Complete local PCO prism of actual pure DD exceptional quartet."""
from pathlib import Path
exec(Path(__file__).with_name('check_projector.py').read_text().split('for p in pair:\n    edge=')[0])
from fractions import Fraction as F
from itertools import product
m.mp.dps=35
J=(F(1,2),)*3+(F(1,2),F(-1,2))
L=(F(1,2),F(-1,2),F(-1,2),F(-1,2),F(1,2))
Q=tuple(-j-l for j,l in zip(J,L))
def mf(q):return m.mpf(q.numerator)/q.denominator
def bos(sp):
    assert all(sum(w[i] for _,w in sp)==0 for i in range(5))
    return m.fprod((p-q)**mf(sum(x*y for x,y in zip(V,W))) for i,(p,V) in enumerate(sp) for q,W in sp[i+1:])
def ps0(pair,xx,zz,yy):
    p,q=pair
    return [(xx,-1),(u,-2 if p in ('E','Y') else 0),(v,-2 if q in ('E','Y') else 0),(t,m.mpf('-.5')),(zz,m.mpf('-.5')),(yy,-2)]
def ghost(pair,gs,C,xx,zz,yy,rest=None,mark=False):
    A,B=gs
    ps=ps0(pair,xx,zz,yy)
    def k(e,f):
        aa,bb=A+e,B+f
        seq=([op('c',rest)] if rest is not None else [])+state(pair[0],u)+state(pair[1],v)+[op('c',t),op('x',yy,1),op('e',A+2*e),op('b',aa),op('e',B+2*f),op('b',bb)]
        if rest is not None or mark:seq.append(op('x',C,0))
        else:seq.extend([op('c',C),op('x',C,1)])
        return ph(ps+[(aa,2),(bb,2)])*wk(seq)
    return m.diff(lambda e:m.diff(lambda f:k(e,f),0),0)/16*bos([(xx,Q),(t,L),(zz,J)])
def matter(pair,G,A,C,xx,zz,yy):
    ps=ps0(pair,xx,zz,yy)
    # J^M J^N contraction all ten Cartesian DD; matter spin sum
    sm=0
    for i in range(5):
        for sign in (1,-1):
            w=tuple(F(sign) if k==i else F(0) for k in range(5))
            sm+=bos([(xx,Q),(t,L),(zz,J),(A,w),(C,tuple(-v for v in w))])
    def k(e):
        gg=G+e
        seq=state(pair[0],u)+state(pair[1],v)+[op('c',t),op('x',yy,1),op('e',G+2*e),op('b',gg)]
        return ph(ps+[(gg,2),(A,1),(C,1)])*wk(seq)
    return m.diff(k,0)*sm/(16*(A-C)**2)
def Hs(pair,C,xx,zz,yy):
    HG=sum(ghost(pair,gs,P,xx,zz,yy) for P,gs in ((C,(a,b)),(b,(a,C)),(a,(b,C))))
    HM=sum(matter(pair,G,A,C0,xx,zz,yy) for G,A,C0 in ((a,b,C),(b,a,C),(C,a,b)))
    return HG,HM
def div(pair,xx,zz,yy):
    xs=[xx,zz,yy]
    out=[]
    for i in range(3):
        def f(q):
            qs=xs.copy();qs[i]=q
            return m.diff(lambda C:ghost(pair,(a,b),C,*qs,rest=qs[i]),c0)
        out.append(m.diff(f,xs[i]))
    return out
def BRSTmark(C,xx,zz,yy,fibre_derivative=1):
    p=('Z','Z'); ps=ps0(p,xx,zz,yy)
    def g(G,P):
        def k(e):
            gg=G+e
            seq=state('Z',u)+state('Z',v)+[op('c',t),op('x',yy,1),op('e',G+2*e),op('b',gg),op('c',P),op('x',P,1),op('x',C,fibre_derivative)]
            return ph(ps+[(gg,2)])*wk(seq)
        return m.diff(k,0)*bos([(xx,Q),(t,L),(zz,J)])/4
    sm=0
    for i in range(5):
        for sign in (1,-1):
            w=tuple(F(sign) if k==i else F(0) for k in range(5))
            sm+=bos([(xx,Q),(t,L),(zz,J),(a,w),(b,tuple(-v for v in w))])
    seq=state('Z',u)+state('Z',v)+[op('c',t),op('x',yy,1),op('x',C,fibre_derivative)]
    hm=ph(ps+[(a,1),(b,1)])*wk(seq)*sm/(4*(a-b)**2)
    return g(a,b),g(b,a),hm
def resid(p,xx,zz,yy):
    h=m.diff(lambda c:sum(Hs(p,c,xx,zz,yy)),c0)
    d=div(p,xx,zz,yy)
    return h-sum(d),h,d
for point in ((x,z,yp),(m.mpf('.08'),m.mpc('.38','.61'),m.mpc('.38','-.61'))):
    arr=[]
    for p in pair:
        r,H,d=resid(p,*point)
        arr.append(r)
        print(p,'residual',m.nstr(r,16))
    assert abs(arr[0]-arr[1])<m.mpf('1e-20')
    assert abs(arr[2])<m.mpf('1e-20') and abs(arr[3])<m.mpf('1e-20')
    G1,G2,M=BRSTmark(c0,*point); G=G1+G2
    assert abs(arr[0]-(G1+G2+M)/2)<m.mpf('1e-20'); print('BRST mark ratio',m.nstr(arr[0]/(G1+G2+M),15))
def integrated(n):
    npts,ww=m.gauss_quadrature(n,'legendre')
    h=m.mpf('.001'); zc=z
    def coords(v):return h*v[0],zc+h*(v[1]+1j*v[2]),m.conj(zc)+h*(v[1]-1j*v[2])
    vol={p:0 for p in pair}; faces={p:[0,0,0] for p in pair}; mark=0
    for i,j,k in product(range(n),repeat=3):
        xx,zz,yy=coords([npts[i],npts[j],npts[k]]); wgt=-2j*h**3*ww[i]*ww[j]*ww[k]
        for p in pair:
            vol[p]+=wgt*(sum(Hs(p,c1,xx,zz,yy))-sum(Hs(p,c0,xx,zz,yy)))
        mark+=wgt*(sum(BRSTmark(c1,xx,zz,yy,0))-sum(BRSTmark(c0,xx,zz,yy,0)))/2
    def V(p,k,X):
        return ghost(p,(a,b),c1,*X,rest=X[k])-ghost(p,(a,b),c0,*X,rest=X[k])
    for i in range(3):
        js=[j for j in range(3) if j!=i]
        for j,k in product(range(n),repeat=2):
            for sign in (-1,1):
                q=[0,0,0];q[i]=sign;q[js[0]]=npts[j];q[js[1]]=npts[k]
                X=coords(q)
                for p in pair:
                    side=-2j*V(p,0,X) if i==0 else -1j*(V(p,1,X)+V(p,2,X)) if i==1 else V(p,2,X)-V(p,1,X)
                    faces[p][i]+=sign*h*h*ww[j]*ww[k]*side
    res={p:vol[p]-sum(faces[p]) for p in pair}
    R=sum(weight[p]*res[p] for p in pair)
    print('finite prism n',n,'residuals',[m.nstr(res[p],14) for p in pair],'BRST mark',m.nstr(mark,14),'signed sum',m.nstr(R,14),flush=True)
    norm=sum(abs(vol[p])+sum(map(abs,faces[p])) for p in pair)
    assert abs(R)/norm<m.mpf('1e-10')
    assert abs(res[pair[0]]-mark)/norm<m.mpf('1e-10')
    return res,mark,R,norm
r2,m2,R2,n2=integrated(2)
r3,m3,R3,n3=integrated(3)
assert abs(m2-m3)/abs(m3)<m.mpf('1e-8')
assert abs(r3[pair[0]]-m3)/abs(m3)<m.mpf('1e-7')
print('PASS nonclosed exceptional individual BRST mark; complete signed compact prism closure')
