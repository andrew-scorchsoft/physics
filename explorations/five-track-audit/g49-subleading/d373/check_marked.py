"""D373 one rigid mark, NS/R BPZ placements, unattached inverse-picture half.
Stripped local Wick components, not the full decorated disk."""
import mpmath as m
from fractions import Fraction as F
from itertools import product
m.mp.dps=55
x,u,v,t=map(m.mpf,('0','1','2','3'))
z=m.mpc('.3','.7'); y=m.conj(z)
a,b,c0,c1=map(m.mpf,('4','5','6','7'))
upper=[tuple(F(s,2) for s in p) for p in product((-1,1),repeat=3) if p.count(-1)%2==0]
lower=[tuple(-s for s in p) for p in upper]
zero3=(F(0),)*3; zero2=(F(0),)*2
j=(F(1),F(1),F(1)); j=tuple(q/2 for q in j)
l=(F(1,2),F(-1,2),F(-1,2)); p=tuple(-q-r for q,r in zip(j,l))
du=(F(1,2),F(-1,2)); dv=tuple(-q for q in du)
def mpf(q):return m.mpf(q.numerator)/q.denominator
def phi(ps):return m.fprod((a-b)**(-q*r) for i,(a,q) in enumerate(ps) for b,r in ps[i+1:])
def bos(sp):
    assert all(sum(q[i] for _,q in sp)==0 for i in range(5))
    return m.fprod((a-b)**mpf(sum(q0*r0 for q0,r0 in zip(q,r))) for i,(a,q) in enumerate(sp) for b,r in sp[i+1:])
def spins(sec,dual,jpos):
    ext=[(x,p+zero2),(t,l+dv),(jpos,j+du)]
    if sec=='NS':
        terms=[[(u,zero3+d),(v,zero3+tuple(-q for q in d))] for d in (du,dv)]
    else:
        terms=[[(u, (tuple(-q for q in r) if dual==u else r)+zero2),
                (v, (r if dual==u else tuple(-q for q in r))+zero2)] for r in lower]
    # The adjacent inverse BPZ matter pairing strips common orientation/cocycle.
    # Common twist determinant factor for two mixed BCCs.
    return sum(bos(ext+term) for term in terms)*(u-v)**m.mpf('-.5')
def bc(bs,cs):
    # cs list (position, derivative?) in fixed CP order; derivative after own c
    rows=[]
    for q in bs:rows.append([(q-r)**(-1-d) for r,d in cs])
    rows.extend([[1 if d==0 else 0 for r,d in cs], [r if d==0 else 1 for r,d in cs],
                 [r*r if d==0 else 2*r for r,d in cs]])
    return m.det(m.matrix(rows))
def etaxi(etas,c,vertical,ypos):
    return m.det(m.matrix([[(q-ypos)**-2,(q-c)**(-1 if vertical==1 else -2)] for q in etas]))
def calculate(sec,dual,c,vertical,jpos=z):
    ypos=m.conj(jpos)
    if sec=='NS':
        ps=[(x,-1),(u,-1),(v,-1),(t,m.mpf('-.5')),(jpos,m.mpf('-.5')),(ypos,-2)]
        assert sum(q for _,q in ps)==-6
        cs=[(u,0),(v,0),(t,0)]
        cs.insert(1 if dual==u else 2,(dual,1))
        # vertical replaces c∂ξ(c) with ξ(c), and restores cχ.
        cs.append((x if vertical else c,0))
        def k(e,f):
            aa=a+e;bb=b+f
            return phi(ps+[(aa,2),(bb,2)])*bc([aa,bb],cs)*etaxi([a+2*e,b+2*f],c,vertical,ypos)
        val=m.diff(lambda e:m.diff(lambda f:k(e,f),0),0)/16
        h=m.mpf('1e-15')
        alt=(k(h,h)-k(h,-h)-k(-h,h)+k(-h,-h))/(64*h*h)
    else:
        ps=[(x,-1),(u,m.mpf('.5') if dual==u else m.mpf('-.5')),
            (v,m.mpf('.5') if dual==v else m.mpf('-.5')),(t,m.mpf('-.5')),
            (jpos,m.mpf('-.5')),(ypos,-2)]
        assert sum(q for _,q in ps)==-4
        cs=[(u,0),(v,0),(t,0),(x if vertical else c,0)]
        def k(e):
            aa=a+e
            return phi(ps+[(aa,2)])*bc([aa],cs)*etaxi([dual,a+2*e],c,vertical,ypos)
        # common -1/4 from ghost PCO times -1/4 from intrinsic R-dual X0
        val=m.diff(k,0)/16
        h=m.mpf('1e-15')
        alt=(k(h)-k(-h))/(32*h)
    assert abs(val-alt)<m.mpf('1e-22')*max(1,abs(val))
    return val*spins(sec,dual,jpos)
# Both inverse-BPZ placements, same order and relative convention as D351 BLIND.
# Vertical integrand derivative computed separately with c held only in eta-xi factor:
# restore cχ in bc and replace ξ by ∂ξ; horizontal all-position correlator is NOT
# this derivative because it has c(c), rather than cχ.
for sec in ('NS','R'):
    vals=[]
    for dual in (u,v):
        hv=calculate(sec,dual,c0,False)
        edge=calculate(sec,dual,c1,True)-calculate(sec,dual,c0,True)
        mid=m.mpf('6.5')
        left=calculate(sec,dual,mid,True)-calculate(sec,dual,c0,True)
        right=calculate(sec,dual,c1,True)-calculate(sec,dual,mid,True)
        assert abs(left+right-edge)<m.mpf('1e-45')*max(1,abs(edge))
        assert abs(hv)>m.mpf('1e-20') and abs(edge)>m.mpf('1e-20')
        # Vertical eta-xi integral with cχ retained, not the horizontal c(c) row.
        numeric=m.diff(lambda c:calculate(sec,dual,c,True),mid)
        assert abs(calculate(sec,dual,mid,2)-numeric)<m.mpf('1e-40')*max(1,abs(numeric))
        refedge=calculate(sec,dual,c1,True,y)-calculate(sec,dual,c0,True,y)
        print(sec,'dual',dual,'reflected endpoint',m.nstr(refedge,15))
        vals.append((hv,edge,refedge))
        print(sec,'dual',dual,'horizontal',m.nstr(hv,15),'vertical endpoint',m.nstr(edge,15))
    print(sec,'placement diff/sum horizontal:',m.nstr(vals[0][0]-vals[1][0],15),m.nstr(vals[0][0]+vals[1][0],15))
    print(sec,'placement diff/sum endpoint:',m.nstr(vals[0][1]-vals[1][1],15),m.nstr(vals[0][1]+vals[1][1],15))
# Genuine finite vertical face: integrate the R-placement sum with the
# D351 reflected-image difference over a small compact closed-position box,
# dx is replaced by dξ, so the remaining base measure is dRe(z) dIm(z).
# The common convention for d²z and BPZ normalization remains stripped.
def redge(zc):
    def ev(q):
        return sum(calculate('R',r,c1,True,q)-calculate('R',r,c0,True,q) for r in (u,v))
    return ev(zc)-ev(m.conj(zc))
def integratebox(n):
    xx,ww=m.gauss_quadrature(n,'legendre')
    h=m.mpf('.002')
    return h*h*sum(ww[i]*ww[k]*redge(z+h*(xx[i]+1j*xx[k])) for i in range(n) for k in range(n))
i3=integratebox(3);i5=integratebox(5)
assert abs(i3-i5)<m.mpf('1e-12')*abs(i5)
assert abs(i5)>m.mpf('1e-8')
print('Finite compact vertical box, ordinary R two placements/reflected difference:',m.nstr(i5,17))
# Independent reduced R spin formula of D351 BLIND, now with the still
# unattached Y. Both BPZ placements must agree with the same external
# normalization, modulo the common pair OPE phase.
ext=[(x,p+zero2),(t,l+dv),(z,j+du)]
extphi=phi([(x,-1),(t,m.mpf('-.5')),(z,m.mpf('-.5')),(y,-2)])
extspin=bos(ext)
ratios=[]
for dual,field in ((u,v),(v,u)):
    ps=[(x,-1),(u,m.mpf('.5') if dual==u else m.mpf('-.5')),
        (v,m.mpf('.5') if dual==v else m.mpf('-.5')),(t,m.mpf('-.5')),
        (z,m.mpf('-.5')),(y,-2)]
    f=(dual-z)/(field-z)+(dual-t)/(field-t)+2*(dual-x)/(field-x)
    raw=phi(ps)*spins('R',dual,z)
    expected=extphi*extspin/(u-v)*f*(dual-y)/(field-y)
    ratios.append(raw/expected)
    print('D351 external spin reduction ratio: dual',dual,m.nstr(raw/expected,15))
assert abs(ratios[0]-ratios[1])<m.mpf('1e-45')
# Second bc calculation: explicit fermionic Wick recursion, no determinant
# until comparison. Overall sign from moving b through the remaining b's
# is constant within each sector. Also differentiates the actual c triple.
def ghost3(cs):
    def bare(r0,r1,r2):return (r1-r0)*(r2-r0)*(r2-r1)
    positions=[r for r,d in cs]
    orders=[d for r,d in cs]
    return m.diff(bare,tuple(positions),tuple(orders))
def wick(bs,cs):
    if not bs:return ghost3(cs)
    q=bs[0]
    return sum((-1)**(len(bs)-1+j)*(q-r)**(-1-d)*wick(bs[1:],cs[:j]+cs[j+1:])
               for j,(r,d) in enumerate(cs))
for sec in ('NS','R'):
    for dual in (u,v):
        for vert in (False,True):
            cs=[(u,0),(v,0),(t,0)]
            if sec=='NS':cs.insert(1 if dual==u else 2,(dual,1))
            cs.append((x if vert else c0,0))
            bs=[a,b] if sec=='NS' else [a]
            assert abs(wick(bs,cs)-(-1)**(len(bs)*(len(bs)-1)//2)*bc(bs,cs))<m.mpf('1e-45')
print('Independent bc Wick recursion: both BPZ placements, both horizontal/vertical rows pass')
