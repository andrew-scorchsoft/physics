"""Actual SWY mixed NS/R ordinary field-dual elementary PCO prism, h=0.
No full string projector or absolute coupling inferred.
"""
import mpmath as m
from fractions import Fraction as F
from itertools import product, combinations
m.mp.dps=40
x,u,v,t=map(m.mpf,('0','1','2','3'))
z=m.mpc('.3','.7');y=m.conj(z)
a,b,c0,c1=map(m.mpf,('4','5','6','7'))
upper=[tuple(F(s,2) for s in p) for p in product((-1,1),repeat=3) if p.count(-1)%2==0]
lower=[tuple(-s for s in p) for p in upper]
zero3=(F(0),)*3;zero2=(F(0),)*2
j=(F(1,2),)*3
l=(F(1,2),F(-1,2),F(-1,2));p=tuple(-q-r for q,r in zip(j,l))
du=(F(1,2),F(-1,2));dv=tuple(-q for q in du)
def mf(q):return m.mpf(q.numerator)/q.denominator
def phi(ps):return m.fprod((a-b)**(-q*r) for i,(a,q) in enumerate(ps) for b,r in ps[i+1:])
def bos(sp):
    assert all(sum(q[i] for _,q in sp)==0 for i in range(5))
    return m.fprod((a-b)**mf(sum(q0*r0 for q0,r0 in zip(q,r))) for i,(a,q) in enumerate(sp) for b,r in sp[i+1:])
def bc(bs,cs):
    rows=[[(q-r)**(-1-d) for r,d in cs] for q in bs]
    rows.extend([[1 if d==0 else 0 for r,d in cs],[r if d==0 else 1 for r,d in cs],
                 [r*r if d==0 else 2*r for r,d in cs]])
    return m.det(m.matrix(rows))
def exts(sec,x,z,y,dual):
    if sec=='R':
        mixed=[(u,m.mpf('.5') if dual==u else m.mpf('-.5')),
               (v,m.mpf('.5') if dual==v else m.mpf('-.5'))]
        terms=[[(u,(tuple(-q for q in r) if dual==u else r)+zero2),
                (v,(r if dual==u else tuple(-q for q in r))+zero2)] for r in lower]
    else:
        mixed=[(u,-1),(v,-1)]
        terms=[[(u,zero3+d),(v,zero3+tuple(-q for q in d))] for d in (du,dv)]
    ps=[(x,-1)]+mixed+[(t,m.mpf('-.5')),(z,m.mpf('-.5')),(y,-2)]
    ext=[(x,p+zero2),(t,l+dv),(z,j+du)]
    return ps,[ext+term for term in terms]
def bcols(sec,x,dual,radius):
    cs=[(u,0),(v,0),(t,0)]
    if sec=='NS' and not radius:cs.insert(1 if dual==u else 2,(dual,1))
    if radius:cs.append((x,0))
    return cs
def ghost(sec,x,z,y,dual,gs,C,rest=None,radius=False):
    ps,terms=exts(sec,x,z,y,dual)
    matter=sum(bos(term) for term in terms)*(u-v)**m.mpf('-.5')
    cs=bcols(sec,x,dual,radius)+[(rest if rest is not None else C,0)]
    def k(*es):
        AA=[g+e for g,e in zip(gs,es)]
        etas=([dual] if sec=='R' else [])+[g+2*e for g,e in zip(gs,es)]
        E=m.det(m.matrix([[(q-y)**-2,(q-C)**(-1 if rest is not None else -2)] for q in etas]))
        return phi(ps+[(gg,2) for gg in AA])*bc(AA,cs)*E
    if sec=='R': val=m.diff(k,0)
    else:val=m.diff(lambda e:m.diff(lambda f:k(e,f),0),0)
    return (-1 if radius else 1)*val*matter/16

def matter_spin(terms,A,C):
    # ND normalised disk current on the genus-zero two-BCC cover;
    # for two DD-side locations the square-root ratio is positive.
    rt=m.sqrt((A-u)*(C-v)/((A-v)*(C-u)))
    K=(rt+1/rt)/2
    sm=0
    for term in terms:
        for i in range(5):
            for sign in (1,-1):
                q=tuple(F(sign) if k==i else F(0) for k in range(5))
                sm+=bos(term+[(A,q),(C,tuple(-a for a in q))])*(K if i>=3 else 1)
    return sm*(u-v)**m.mpf('-.5')/(A-C)**2
def matter(sec,x,z,y,dual,A,C,G=None,radius=False):
    ps,terms=exts(sec,x,z,y,dual)
    cs=bcols(sec,x,dual,radius)
    sm=matter_spin(terms,A,C)
    if sec=='R':
        pref=phi(ps+[(A,1),(C,1)])*bc([],cs)*(dual-y)**-2
    else:
        def k(e):
            gg=G+e
            return phi(ps+[(gg,2),(A,1),(C,1)])*bc([gg],cs)*(G+2*e-y)**-2
        pref=m.diff(k,0)
    return (-1 if not radius else 1)*pref*sm/16
def hs(sec,x,z,y,dual,c,radius=False):
    coords=[a,c] if sec=='R' else [a,b,c]
    vals=[]
    for C in coords: vals.append(ghost(sec,x,z,y,dual,[q for q in coords if q!=C],C,radius=radius))
    if sec=='R': vals.append(matter(sec,x,z,y,dual,a,c))
    else:
        for G in coords:
            A,C=[q for q in coords if q!=G]
            vals.append(matter(sec,x,z,y,dual,A,C,G,radius))
    return vals
def HD(sec,x,z,y,dual,radius=False):
    return sum(hs(sec,x,z,y,dual,c1,radius))-sum(hs(sec,x,z,y,dual,c0,radius))
def V(sec,x,z,y,dual,i,radius=False):
    # Radius face with its own b0 omitted is the translation-prism V_x;
    # other faces retain b0 action on the NS ghost dual.
    use_rad=radius and i!=0
    rest=(x,z,y)[i]
    gs=[a] if sec=='R' else [a,b]
    return ghost(sec,x,z,y,dual,gs,c1,rest,use_rad)-ghost(sec,x,z,y,dual,gs,c0,rest,use_rad)
def dV(sec,x,z,y,dual,i,radius=False):
    if radius and i==0:return m.mpf(0) # all L0=0: no slope dependence
    vs=[x,z,y]
    def k(q):
        vv=list(vs);vv[i]=q
        return V(sec,*vv,dual,i,radius)
    return m.diff(k,vs[i])
def check(sec,x,z,y,dual,radius=False):
    h=HD(sec,x,z,y,dual,radius)
    parts=[dV(sec,x,z,y,dual,i,radius) for i in range(3)]
    assert abs(h+sum(parts))<m.mpf('1e-28')*max(1,abs(h),sum(map(abs,parts)))
    return h,parts

for sec in ('R','NS'):
    for dual in (u,v):
        H,parts=check(sec,x,z,y,dual)
        print(sec,dual,'horizontal difference',m.nstr(H,15),'div parts',[m.nstr(p,12) for p in parts])
        check(sec,m.mpf('.08'),m.mpc('.38','.61'),m.mpc('.38','-.61'),dual)
        if sec=='NS':
            H,parts=check(sec,x,z,y,dual,True)
            print('NS radius',dual,'difference',m.nstr(H,15),'div parts',[m.nstr(p,12) for p in parts])
# finite elementary prism: base real x,U,V, z=U+iV, y=U−iV.
# d x d z d y = −2i d x dU dV.
# P=V_x dz∧dy−V_z dx∧dy+V_y dx∧dz,
# real oriented face components = (−2i V_x,−i(V_z+V_y),V_y−V_z).
def integrated(sec,dual,n):
    nn,ww=m.gauss_quadrature(n,'legendre')
    cen=[m.mpf('0'),m.mpf('.3'),m.mpf('.7')];width=m.mpf('.001')
    def coords(vv):return vv[0],m.mpc(vv[1],vv[2]),m.mpc(vv[1],-vv[2])
    vol=-2j*width**3*sum(ww[i]*ww[jj]*ww[k]*HD(sec,*coords([cen[0]+width*nn[i],cen[1]+width*nn[jj],cen[2]+width*nn[k]]),dual) for i,jj,k in product(range(n),repeat=3))
    faces=[]
    for i in range(3):
        others=[q for q in range(3) if q!=i]
        fi=0
        for sg in (-1,1):
            for jj,k in product(range(n),repeat=2):
                vv=cen.copy();vv[i]+=sg*width;vv[others[0]]+=width*nn[jj];vv[others[1]]+=width*nn[k]
                xx,zz,yy=coords(vv)
                if i==0:vvv=-2j*V(sec,xx,zz,yy,dual,0)
                else:
                    vz=V(sec,xx,zz,yy,dual,1);vy=V(sec,xx,zz,yy,dual,2)
                    vvv=-1j*(vz+vy) if i==1 else vy-vz
                fi+=sg*ww[jj]*ww[k]*vvv*width**2
        faces.append(fi)
    return vol,faces
for sec in ('R','NS'):
    vol,faces=integrated(sec,u,3)
    vol2,faces2=integrated(sec,u,4)
    assert abs(vol-vol2)<m.mpf('1e-11')*max(m.mpf('1e-9'),abs(vol2))
    assert abs(vol2+sum(faces2))<m.mpf('1e-11')*max(m.mpf('1e-9'),abs(vol2))
    assert abs(vol2)>m.mpf('1e-9')
    print(sec,'finite prism volume',m.nstr(vol2,15),'faces',[m.nstr(p,15) for p in faces2], 'residual',m.nstr(vol2+sum(faces2),6))
print('All projected PCO allocations, translation/radius Stokes and finite prisms passed.')
