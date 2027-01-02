"""Fixtures: closure of the decorated multi-form, SL(2), X.Y -> 1/4, pole cancellation."""
import numpy as np, engine as E, itertools
from engine import pt, corr
rng=np.random.default_rng(3)
def rc(): return rng.normal()+1j*rng.normal()
# ---- closure: coordinates q = (zD, loga, zY, u, zV, zYA, zW, r, a, p); form degree 3
names=['D','la','Y','a','u','V','YA','W','mu','p']
def form(q,dirs,kind):
    nB=len(dirs)
    i={n:k for k,n in enumerate(names)}
    def P(n): return pt(q[i[n]],[d[i[n]] for d in dirs],[d[i['la']] for d in dirs] if n=='D' else ())
    B=[('B',k) for k in range(nB)]
    if kind=='collar':
        ops=B+[('D',P('D')),('Y',P('Y')),('X',P('a')),('X',P('u')),('V',P('V')),('Y',P('YA')),('W',P('W')),('mu',P('mu')),('X',P('p'))]
    else:
        ops=B+[('D',P('D')),('Y',P('Y')),('X',P('a')),('V',P('V')),('W',P('W')),('mu',P('mu')),('X',P('p'))]
    return corr(ops,nB)
def closure(kind,sm=1.0,h=2e-3):
    E.SM=sm
    q=np.array([rc() for _ in names])*1.2
    D=[np.array([rc() for _ in names]) for _ in range(4)]
    tot=0;mx=0
    for k in range(4):
        rest=[D[j] for j in range(4) if j!=k]
        # 8th order central difference (holomorphic)
        cs=[4/5,-1/5,4/105,-1/280]
        d=sum(c*(form(q+m*h*D[k],rest,kind)-form(q-m*h*D[k],rest,kind)) for m,c in zip((1,2,3,4),cs))/h
        tot+=(-1)**k*d; mx=max(mx,abs(d))
    return abs(tot)/mx
res={}
for sm in (1.0,-1.0):
    for kind in('fill','collar'):
        res[sm,kind]=[closure(kind,sm) for _ in range(4)]
        print('closure SM=%+d %s'%(sm,kind),['%.1e'%x for x in res[sm,kind]])
for kind in('fill','collar'):
    assert max(res[-1.0,kind])<1e-6 and min(res[1.0,kind])>1e-2
E.SM=-1.0
# ---- SL(2)
def mob(M,z): return (M[0]*z+M[1])/(M[2]*z+M[3])
for kind in('fill','collar'):
    for _ in range(3):
        q=np.array([rc() for _ in names]); dirs=[np.array([rc() for _ in names]) for _ in range(3)]
        M=[rc() for _ in range(4)]; det=M[0]*M[3]-M[1]*M[2]
        q2=q.copy(); d2=[]
        for k,n in enumerate(names):
            if n!='la': q2[k]=mob(M,q[k])
        for d in dirs:
            e=d.copy()
            for k,n in enumerate(names):
                if n!='la': e[k]=d[k]*det/(M[2]*q[k]+M[3])**2
            # log of map derivative: la' = la + log f'(z), f''/f' = -2M2/(M2 z+M3)
            e[names.index('la')]=d[names.index('la')]-2*M[2]/(M[2]*q[0]+M[3])*d[0]
            d2.append(e)
        r=form(q2,d2,kind)/form(q,dirs,kind)
        assert abs(r-1)<1e-7,(kind,r)
print('SL2 ok')
# ---- X(a->y)Y -> 1/4: collar form with u->YA equals 1/4 fill form (YA decoration drops out)
q=np.array([rc() for _ in names]); dirs=[np.array([rc() for _ in names]) for _ in range(3)]
iu=names.index('u');iy=names.index('YA')
for d in dirs: d[iu]=d[iy]
lim=[]
for eps in (1e-3,5e-4):
    f=lambda e:form(np.where(np.arange(len(names))==iu,q[iy]+e,q),dirs,'collar')
    lim.append((f(eps)+f(-eps)+f(1j*eps)+f(-1j*eps))/4/form(q,dirs,'fill'))
print('X.Y ratio',lim); assert abs(lim[1]-0.25)<1e-6
# ---- pole order of X(a)X(u) at random point: at most 2
c=[]
for eps in (1e-2,1e-3):
    n=32;th=np.exp(2j*np.pi*np.arange(n)/n)
    v=np.array([form(np.where(np.arange(len(names))==iu,q[names.index('a')]+eps*t,q),dirs,'collar') for t in th])
    c.append([ (v*th**m).mean()*eps**m for m in range(0,5)])
print('Laurent coeffs a-u (order0..4)',np.round(c[0],8)); 
assert abs(c[0][4])<1e-6*abs(c[0][2])   # order 3 only through the relative velocity, d xi(a) X(u)
for d in dirs: d[iu]=d[names.index('a')]
v=np.array([form(np.where(np.arange(len(names))==iu,q[names.index('a')]+1e-2*t,q),dirs,'collar') for t in th])
c3=[(v*th**m).mean()*1e-2**m for m in range(5)]
print('same-velocity Laurent',np.round(c3,6)); assert abs(c3[3])+abs(c3[4])<1e-6*abs(c3[2])
print('ALL FIXTURES OK')
# ---- vertical segments: moving a PCO at fixed other points integrates to the xi difference (sign included)
x,wx=np.polynomial.legendre.leggauss(40); s=(x+1)/2; wx=wx/2
d1,d2=[np.array([rc() for _ in names]) for _ in range(2)]; z0=np.zeros(len(names))
i={n:k for k,n in enumerate(names)}
def P(n,z=None,dd=None,ds=0*s):
    return pt(q[i[n]] if z is None else z,[d1[i[n]] if dd is None else dd[0],d2[i[n]] if dd is None else dd[1],ds],[d1[i['la']],d2[i['la']],0.] if n=='D' else ())
path=q[i['u']]+(q[i['YA']]-q[i['u']])*s+1.3*s*(1-s); dp_=(q[i['YA']]-q[i['u']])+1.3*(1-2*s)
# velocities of u also interpolate (u->YA attached at the end)
vu=[d[i['u']]*(1-s)+d[i['YA']]*s for d in(d1,d2)]
tail=[('V',P('V')),('Y',P('YA')),('W',P('W')),('mu',P('mu')),('X',P('p'))]
head=[('D',P('D')),('Y',P('Y')),('X',P('a'))]
# hold d_u = 0 in the other directions: then B_1,B_2 do not act on xi, and the integral is exact
num=(wx*corr([('B',0)]+head+[('B',1),('B',2),('X',pt(path,[0.,0.,dp_]))]+tail,3)).sum()
ver=corr([('B',0)]+head+[('B',1),('xi',[(1.,q[i['YA']]),(-1.,q[i['u']])])]+tail,3)
print('upper vertical ratio',num/ver); assert abs(num/ver-1)<1e-7
pa,pb=q[i['p']],rc()
path=pa+(pb-pa)*s
ops=lambda P1,X:P1+[('D',P('D')),('Y',P('Y')),('X',P('a')),('B',1),('B',2),('V',P('V')),('W',P('W')),('mu',P('mu'))]+X
dd2=[0,0]
def corr3(P1,X): # use directions: 0 -> moving p only, 1->d1, 2->d2
    def Q(n): return pt(q[i[n]],[0.,d1[i[n]],d2[i[n]]],[0.,d1[i['la']],d2[i['la']]] if n=='D' else ())
    return corr(P1+[('D',Q('D')),('Y',Q('Y')),('X',Q('a')),('B',1),('B',2),('V',Q('V')),('W',Q('W')),('mu',Q('mu'))]+X,3)
num=(wx*corr3([('B',0)],[('X',pt(path,[(pb-pa)*np.ones_like(s),0.,0.]))])).sum()
ver=corr3([('xi',[(1.,pb),(-1.,pa)])],[])
print('lower vertical ratio',num/ver); assert abs(num/ver-1)<1e-7
print('VERTICAL FIXTURES OK')
