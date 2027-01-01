#!/usr/bin/env python3
"""Exact kinematic and Maxwell Ward checks for a common tangent null plane."""
import itertools
import random
import sympy as s

I = s.I
eta4 = s.diag(-1,1,1,1)
eta10 = s.diag(-1,*([1]*9))
z4 = s.zeros(4,1)
def dot(a,b,g):
    return (a.T*g*b)[0].expand()
def pad(a):
    return a.col_join(s.zeros(6,1))
def down(a,g):
    return g*a
def outer(a,b):
    return a*b.T
def fform(p,e,g):
    p,e=down(p,g),down(e,g)
    return outer(p,e)-outer(e,p)
def cross_f(A,B,g):
    return s.trace(g*A*g*B.T).expand()/2
def pol(p,l,g):
    p,l=down(p,g),down(l,g)
    return g-outer(p,l)-outer(l,p)
def contract(E,F,g):
    return s.trace(g*E*g*F.T).expand()
def normzero(M):
    return all(s.expand(x)==0 for x in M)
def bivector(a,b):
    return s.Matrix([a[i]*b[j]-a[j]*b[i] for i,j in itertools.combinations(range(4),2)])
def wedge(a,b,g):
    return fform(a,b,g)
# Twelve isotropic planes; their simple bivectors span Lambda^2.
units=[s.eye(4)[:,i] for i in range(4)]
planes=[]
for i in range(1,4):
    j,k=[x for x in range(1,4) if x!=i]
    for ns,ms in itertools.product((-1,1),repeat=2):
        n=units[0]+ns*units[i]
        m=units[j]+ms*I*units[k]
        L=n.row_join(m)
        assert normzero(L.T*eta4*L)
        planes.append(L)
assert s.Matrix.hstack(*[bivector(L[:,0],L[:,1]) for L in planes]).rank()==6
def common_ref(p,k):
    V=p[:4,0].row_join(k[:4,0])
    for L in planes:
        B=V.T*eta4*L
        if s.expand(B.det()) != 0:
            refs=(L*B.inv()).applyfunc(s.simplify)
            return pad(refs[:,0]),pad(refs[:,1])
    raise AssertionError("Tangent projections dependent")
# Exact real-null fixtures from rational stereographic parametrisation
def null10(z):
    n=sum(x*x for x in z)
    return s.Matrix([1+n,2*z[0],2*z[1],1-n,*[2*x for x in z[2:]]])
rng=random.Random(394)
cases=[]
for _ in range(18):
    p=null10([s.Rational(rng.randint(-3,3),3) for _ in range(8)])
    k=null10([s.Rational(rng.randint(-3,3),3) for _ in range(8)])
    if p[:4,0].row_join(k[:4,0]).rank()==2 and dot(p,k,eta10)!=0:
        cases.append((p,k))
# complex tangent, real normal null examples (damped normal phases)
cases.append((s.Matrix([0,2*I,0,0,2,0,0,0,0,0]),
              s.Matrix([0,0,3*I,0,1,2,2,0,0,0])))
for p,k in cases:
    assert dot(p,p,eta10)==dot(k,k,eta10)==0
    lp,lk=common_ref(p,k)
    for r,l,o in [(p,lp,k),(k,lk,p)]:
        assert normzero(l[4:10,0])
        assert dot(r,l,eta10)==1
        assert dot(o,l,eta10)==dot(l,l,eta10)==0
        ep=pol(r,l,eta10)
        assert normzero(ep*r) and contract(ep,ep,eta10)==8  # unnormalised
        D=s.diag(*([1]*4+[-1]*6))
        # D3 normal scalar factor, tensor E (un-normalised e)
        # tr(E D) p_a - 4 (p_parallel E)_a = 4 p_parallel^2 l_a.
        rt=r[:4,0].col_join(s.zeros(6,1))
        ra=down(r,eta10)[4:10,0]
        tr=s.trace(eta10*ep*D)
        measured=tr*ra-4*(rt.T*ep).T[4:10,0]
        assert normzero(measured)
    assert dot(lp,lk,eta10)==0
    ep,ek=pol(p,lp,eta10),pol(k,lk,eta10)
    assert contract(ep,ek,eta10)==6
    mutualp=k/dot(p,k,eta10)
    mutualk=p/dot(p,k,eta10)
    assert contract(pol(p,mutualp,eta10),pol(k,mutualk,eta10),eta10)==8
    # Mixed Lie derivative of flat metric vanishes, not product of inverse metrics.
    hp=eta10-ep
    hk=eta10-ek
    liepk=dot(lp,k,eta10)*hk + outer(down(p,eta10),hk*lp)+outer(hk*lp,down(p,eta10))
    assert normzero(liepk)
    assert normzero(dot(lp,k,eta10)*lk-dot(lk,p,eta10)*lp)
    hmix=hp*eta10*hk+hk*eta10*hp
    assert normzero(hmix-dot(p,k,eta10)*(outer(down(lp,eta10),down(lk,eta10))+outer(down(lk,eta10),down(lp,eta10))))
    assert not normzero(hmix)
    # RR lift reference change coexact: i_p(l wedge dl wedge p) = dl wedge p.
    dl=lp-mutualp
    # use old reference mutualp (p . old = 1)
    con=(dot(p,mutualp,eta10)*wedge(dl,p,eta10)
         -dot(p,dl,eta10)*wedge(mutualp,p,eta10)
         +dot(p,p,eta10)*wedge(mutualp,dl,eta10))
    assert normzero(con-wedge(dl,p,eta10))
# Test Maxwell stress/leg cancellation at finite q, with one precisely finite
# inverse-pole quotient even though the reference has no normal component.
p=s.Matrix([2,0,0,0,2,0,0,0,0,0])
k=s.Matrix([3,1,0,0,2,2,0,0,0,0])
# Explicit maximal null plane; dual basis gives l_p=(-n-3m)/2.
L=s.Matrix([[1,0],[0,1],[0,I],[1,0]])
V=p[:4,0].row_join(k[:4,0])
lp=(L*(V.T*eta4*L).inv())[:,0]
assert normzero(lp-s.Matrix([-s.Rational(1,2),-s.Rational(3,2),-3*I/2,-s.Rational(1,2)]))
t=s.symbols('t', nonzero=True)
q=t*p[:4,0]
xi=lp/t
a=s.Matrix([1,0,0,-1])
e=s.Matrix([0,0,1,0])
ell=a+q
H=s.Matrix([1,0,0,-(1+2*t)])
assert s.expand(dot(a,a,eta4))==0 and dot(a,e,eta4)==0
assert s.expand(dot(ell,H,eta4))==0 and dot(e,H,eta4)==0
B=H/dot(ell,ell,eta4) # a whole open propagator, not just residue
FA=fform(a,e,eta4); FB=fform(-ell,B,eta4)
h=outer(down(q,eta4),down(xi,eta4))+outer(down(xi,eta4),down(q,eta4))
ginv_var=-eta4*h*eta4
weight=s.trace(eta4*h)/2
dg = weight*cross_f(FA,FB,eta4) + s.trace(ginv_var*FA*eta4*FB.T+eta4*FA*ginv_var*FB.T)/2
# L_xi A in Fourier, suppress common factor i
da=dot(xi,a,eta4)*e+q*dot(xi,e,eta4)
db=dot(xi,-ell,eta4)*B+q*dot(xi,B,eta4)
da_term=cross_f(fform(ell,da,eta4),FB,eta4)
db_term=cross_f(FA,fform(-a,db,eta4),eta4)
assert s.simplify(db_term)==0
assert s.simplify(dg+da_term+db_term)==0
assert s.simplify(dot(da,H,eta4))==3*I
assert s.simplify(dg)==3*I
# Agmon total derivative, fixed equal-end cutoff then soften versus analytic endpoint.
y,eps=s.symbols('y eps',positive=True)
primitive=y/(1+y)**2
bad=s.simplify(primitive.subs(y,1-eps)-primitive.subs(y,eps))
assert s.limit(bad,eps,0,dir='+')==s.Rational(1,4)
# gauge contraction difference in normalized e(p):e(k)=6/8 vs 8/8
assert 4*(s.Rational(6,8)-s.Rational(8,8))*s.Rational(1,4)==-s.Rational(1,4)
print(f'{len(cases)} exact generic null-pair fixtures; maximal tangent null plane, mutual and auxiliary constraints; RR lift coexact.')
print('Maxwell pure-gauge stress vertex + external leg cancels exactly, but sewn finite quotient = 3i.')
print('Unmatched fixed-cut Agmon derivative endpoint differs by -N/4 between two reference choices.')
