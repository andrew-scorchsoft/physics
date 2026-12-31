"""D374 source-local fibre and base closure check (ordinary mixed ground projection)."""
import mpmath as m
from fractions import Fraction as F
from itertools import product
# Import definitions only; D373 checks are run separately.
from pathlib import Path
exec((Path(__file__).resolve().parents[1]/'d373'/'check_marked.py').read_text().split('# Both inverse-BPZ placements')[0])
m.mp.dps=40
def Rprimitive(dual,a,c,xx=x,zz=z,yy=y,missing='x',horizontal=False):
    ps=[(xx,-1),(u,m.mpf('.5') if dual==u else m.mpf('-.5')),
            (v,m.mpf('.5') if dual==v else m.mpf('-.5')),(t,m.mpf('-.5')),
            (zz,m.mpf('-.5')),(yy,-2)]
    cs=[(u,0),(v,0),(t,0),(c if horizontal else {'x':xx,'z':zz,'y':yy}[missing],0)]
    def k(e):
        aa=a+e
        return phi(ps+[(aa,2)])*bc([aa],cs)*etaxi([dual,a+2*e],c,not horizontal,yy)
    ext=[(xx,p+zero2),(t,l+dv),(zz,j+du)]
    terms=[[(u, (tuple(-q for q in r) if dual==u else r)+zero2),
                (v, (r if dual==u else tuple(-q for q in r))+zero2)] for r in lower]
    spin=sum(bos(ext+term) for term in terms)*(u-v)**m.mpf('-.5')
    return m.diff(k,0)*spin/16
for dual in (u,v):
    lhs=m.diff(lambda aa:m.diff(lambda cc:Rprimitive(dual,aa,cc),c0),a)
    rhs=m.diff(lambda aa:m.diff(lambda cc:Rprimitive(dual,cc,aa),c0),a)
    assert abs(lhs-rhs)<m.mpf('1e-28')*max(abs(lhs),1)
    print('R fibre mixed derivatives',dual,m.nstr(lhs,12),m.nstr(rhs,12),'difference',m.nstr(lhs-rhs,12))
def Rmatter(dual,a,c,xx=x,zz=z,yy=y):
    ps=[(xx,-1),(u,m.mpf('.5') if dual==u else m.mpf('-.5')),
            (v,m.mpf('.5') if dual==v else m.mpf('-.5')),(t,m.mpf('-.5')),
            (zz,m.mpf('-.5')),(yy,-2),(a,1),(c,1)]
    ext=[(xx,p+zero2),(t,l+dv),(zz,j+du)]
    pairs=[[(u, (tuple(-q for q in r) if dual==u else r)+zero2),
                (v, (r if dual==u else tuple(-q for q in r))+zero2)] for r in lower]
    twist=m.sqrt((a-u)*(c-v)/((a-v)*(c-u)))
    nd=(twist+1/twist)/2
    total=0
    for pair in pairs:
        for i in range(5):
            for sign in (-1,1):
                e=tuple(F(sign) if k==i else F(0) for k in range(5))
                total+=bos(ext+pair+[(a,e),(c,tuple(-q for q in e))])*(nd if i>=3 else 1)
    return phi(ps)*bc([],[(u,0),(v,0),(t,0)])*(dual-yy)**-2*total*(u-v)**m.mpf('-.5')/(16*(a-c)**2)
for dual in (u,v):
    def Hg(cc):
        return Rprimitive(dual,a,cc,horizontal=True)+Rprimitive(dual,cc,a,horizontal=True)
    dh=m.diff(Hg,c0)
    dm=m.diff(lambda cc:Rmatter(dual,a,cc),c0)
    div=0
    for i,name in enumerate(('x','z','y')):
        q=[x,z,y]
        def f(s):
            qq=q.copy();qq[i]=s
            return m.diff(lambda cc:Rprimitive(dual,a,cc,*qq,missing=name),c0)
        div+=m.diff(f,q[i])
    assert abs(dh+div-dm)<m.mpf('1e-28')*max(abs(dm),1)
    print('R full closure components',dual,'dHg',m.nstr(dh,13),'dHm',m.nstr(dm,13),'div',m.nstr(div,13),'ratio',m.nstr((dh+div)/dm,13))
def NSprimitive(dual,a,b,c,xx=x,zz=z,yy=y,missing='x',horizontal=False):
    ps=[(xx,-1),(u,-1),(v,-1),(t,m.mpf('-.5')),(zz,m.mpf('-.5')),(yy,-2)]
    cs=[(u,0),(v,0),(t,0)]
    cs.insert(1 if dual==u else 2,(dual,1))
    cs.append((c if horizontal else {'x':xx,'z':zz,'y':yy}[missing],0))
    def k(e,f):
        aa=a+e;bb=b+f
        return phi(ps+[(aa,2),(bb,2)])*bc([aa,bb],cs)*etaxi([a+2*e,b+2*f],c,not horizontal,yy)
    ext=[(xx,p+zero2),(t,l+dv),(zz,j+du)]
    pairs=[[(u,zero3+d),(v,zero3+tuple(-q for q in d))] for d in (du,dv)]
    spin=sum(bos(ext+pair) for pair in pairs)*(u-v)**m.mpf('-.5')
    return m.diff(lambda e:m.diff(lambda f:k(e,f),0),0)*spin/16
def NSmatter(dual,g,a,c,xx=x,zz=z,yy=y):
    ps=[(xx,-1),(u,-1),(v,-1),(t,m.mpf('-.5')),(zz,m.mpf('-.5')),(yy,-2),(a,1),(c,1)]
    cs=[(u,0),(v,0),(t,0)]
    cs.insert(1 if dual==u else 2,(dual,1))
    ext=[(xx,p+zero2),(t,l+dv),(zz,j+du)]
    pairs=[[(u,zero3+d),(v,zero3+tuple(-q for q in d))] for d in (du,dv)]
    tw=m.sqrt((a-u)*(c-v)/((a-v)*(c-u)))
    nd=(tw+1/tw)/2
    total=0
    for pair in pairs:
        for i in range(5):
            for sign in (-1,1):
                e=tuple(F(sign) if k==i else F(0) for k in range(5))
                total+=bos(ext+pair+[(a,e),(c,tuple(-q for q in e))])*(nd if i>=3 else 1)
    def k(e):
        return phi(ps+[(g+e,2)])*bc([g+e],cs)*(g+2*e-yy)**-2
    return m.diff(k,0)*total*(u-v)**m.mpf('-.5')/(16*(a-c)**2)
for dual in (u,v):
    lhs=m.diff(lambda aa:m.diff(lambda cc:NSprimitive(dual,aa,b,cc),c0),a)
    rhs=m.diff(lambda aa:m.diff(lambda cc:NSprimitive(dual,cc,b,aa),c0),a)
    assert abs(lhs-rhs)<m.mpf('1e-28')*max(abs(lhs),1)
    def Hg(cc):
        return sum(NSprimitive(dual,A,B,C,horizontal=True) for A,B,C in ((a,b,cc),(a,cc,b),(b,cc,a)))
    def Hm(cc):
        return sum(NSmatter(dual,G,A,C) for G,A,C in ((a,b,cc),(b,a,cc),(cc,a,b)))
    dh=m.diff(Hg,c0);dm=m.diff(Hm,c0);div=0
    for i,name in enumerate(('x','z','y')):
        q=[x,z,y]
        def f(s):
            qq=q.copy();qq[i]=s
            return m.diff(lambda cc:NSprimitive(dual,a,b,cc,*qq,missing=name),c0)
        div+=m.diff(f,q[i])
    assert abs(dh+div-dm)<m.mpf('1e-28')*max(abs(dm),1)
    print('NS full closure components',dual,'dHg',m.nstr(dh,13),'dHm',m.nstr(dm,13),'div',m.nstr(div,13),'ratio',m.nstr((dh+div)/dm,13))
# Complete finite change-of-section box: x, Re z and Im z.
# Three-restored-row vertical primitives are endpoint differences.
def allH(sec,dual,C,xx,zz,yy):
    if sec=='R':
        return Rprimitive(dual,a,C,xx,zz,yy,horizontal=True)+Rprimitive(dual,C,a,xx,zz,yy,horizontal=True)-Rmatter(dual,a,C,xx,zz,yy)
    return sum(NSprimitive(dual,A,B,C0,xx,zz,yy,horizontal=True) for A,B,C0 in ((a,b,C),(a,C,b),(b,C,a)))-sum(NSmatter(dual,G,A,C0,xx,zz,yy) for G,A,C0 in ((a,b,C),(b,a,C),(C,a,b)))
def allV(sec,dual,coord,xx,zz,yy):
    if sec=='R':return Rprimitive(dual,a,c1,xx,zz,yy,missing=coord)-Rprimitive(dual,a,c0,xx,zz,yy,missing=coord)
    return NSprimitive(dual,a,b,c1,xx,zz,yy,missing=coord)-NSprimitive(dual,a,b,c0,xx,zz,yy,missing=coord)
def box(sec,dual,n):
    h=m.mpf('.002')
    pts,weights=m.gauss_quadrature(n,'legendre')
    def xyz(q):return q[0],z+h*(q[1]+1j*q[2]),y+h*(q[1]-1j*q[2])
    # first coordinate x has length h as well
    def at(q):
        q=[h*q[0],q[1],q[2]]
        return xyz(q)
    H=h**3*sum(weights[i]*weights[j]*weights[k]*(allH(sec,dual,c1,*at([pts[i],pts[j],pts[k]]))-allH(sec,dual,c0,*at([pts[i],pts[j],pts[k]]))) for i in range(n) for j in range(n) for k in range(n))
    def face(idx,sgn,i,j):
        q=[None]*3;q[idx]=sgn
        others=[k for k in range(3) if k!=idx]
        q[others[0]]=pts[i];q[others[1]]=pts[j]
        X=at(q)
        if idx==0:return allV(sec,dual,'x',*X)
        vz=allV(sec,dual,'z',*X);vy=allV(sec,dual,'y',*X)
        return (vz+vy)/2 if idx==1 else 1j*(vy-vz)/2
    V=[h*h*sum(weights[i]*weights[j]*(face(idx,1,i,j)-face(idx,-1,i,j)) for i in range(n) for j in range(n)) for idx in range(3)]
    return H,V
for sec in ('R','NS'):
    for dual in (u,v):
        H,V=box(sec,dual,3)
        residual=abs(H+sum(V))/(abs(H)+sum(abs(q) for q in V))
        print('complete compact change box',sec,dual,'H=',m.nstr(H,13),'side fluxes=',[m.nstr(v,13) for v in V],'relative residual',m.nstr(residual,8),flush=True)
        assert residual<m.mpf('1e-10')
# Level-zero NS off-shell BRST field QP=-d A. When the ordinary P end
# is replaced by its ghost-two partner, both duals are present. The
# four-form has all 3 base translations plus the c fibre; no restored c.
def NS_Qmark():
    ps=[(x,-1),(u,-1),(v,-1),(t,m.mpf('-.5')),(z,m.mpf('-.5')),(y,-2)]
    cs=[(u,0),(u,1),(v,0),(v,1),(t,0)]
    def k(e,f):
        aa=a+e;bb=b+f
        return phi(ps+[(aa,2),(bb,2)])*bc([aa,bb],cs)*etaxi([a+2*e,b+2*f],c0,False,y)
    return m.diff(lambda e:m.diff(lambda f:k(e,f),0),0)*spins('NS',u,z)/16
qq=NS_Qmark()
assert abs(qq)>1
print('NS individual nonclosed Q-mark four-form, coefficient of −d:',m.nstr(qq,15))
# Independent shifted/reflected base fixture, check the complete closure per
# placement without relying on the previous finite box or special geometry.
for sec in ('R','NS'):
    for dual in (u,v):
        qq=[m.mpf('-.17'),m.mpc('.44','-.61'),m.mpc('.44','.61')]
        C=m.mpf('6.43')
        dh=m.diff(lambda cc:allH(sec,dual,cc,*qq),C)
        div=0
        for i,name in enumerate(('x','z','y')):
            def f(s):
                qs=qq.copy();qs[i]=s
                if sec=='R':return m.diff(lambda cc:Rprimitive(dual,a,cc,*qs,missing=name),C)
                return m.diff(lambda cc:NSprimitive(dual,a,b,cc,*qs,missing=name),C)
            div+=m.diff(f,qq[i])
        err=abs(dh+div)/max(abs(dh),abs(div),1)
        assert err<m.mpf('1e-28')
        print('shifted/reflected base closure',sec,dual,m.nstr(err,10))
