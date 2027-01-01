#!/usr/bin/env python3
"""D402 actual zero-momentum mixed NS quartic; signed vertical primitive and
exact SWY B.1 collar. No import of another repository calculation.
"""
import sympy as sp
import mpmath as mp
R = sp.Rational
x, p, Z, e, f, u, b, y = sp.symbols("x p Z e f u b y")

# bc, eta-xi, bosonized phi, normal psi, remaining tangent mixed matter.
# D = mixed matter primary, h=1/2; M=G_{-1/2}D/2, h=1.
order = {"c":0, "b":0, "xi":1, "eta":1, "ph":2, "psi":3,
         "D":4, "M":4, "G":4}
def par(a):
    return a[2] % 2 if a[0] == "ph" else int(a[0] != "M")
def c3(t):
    return (t[0]-t[1])*(t[0]-t[2])*(t[1]-t[2])
def corr(fl):
    """Ordered stripped free-field correlator; omit the common -C and spin
    epsilon/delta. GMD is fixed by N=1 algebra, not guessed from transport.
    """
    fl=[(a[0],sp.sympify(a[1]),*a[2:]) for a in fl]
    sg=(-1)**sum(par(a)*par(bb) for i,a in enumerate(fl)
                  for bb in fl[i+1:] if order[a[0]]>order[bb[0]])
    d={i:[a for a in fl if order[a[0]]==i] for i in range(5)}
    A=sp.Integer(sg)
    bc=d[0]
    if len(bc)==3 and all(a[0]=="c" for a in bc):
        A*=c3([a[1] for a in bc])
    elif len(bc)==5 and bc[0][0]=="b":
        z0=bc[0][1]; cs=[a[1] for a in bc[1:]]
        A*=sum((-1)**i*c3(cs[:i]+cs[i+1:])/(z0-a)
               for i,a in enumerate(cs))
    else:return sp.S(0)
    gh=d[1]
    if len(gh)==2:
        assert {a[0] for a in gh}=={"xi","eta"}
        A/=gh[0][1]-gh[1][1]
    elif gh:return sp.S(0)
    ph=d[2]
    if sum(a[2] for a in ph)!=-2:return sp.S(0)
    for i,a in enumerate(ph):
        for bb in ph[i+1:]:
            A*=(a[1]-bb[1])**(-a[2]*bb[2])
    n=d[3]
    if len(n)==2:A/=n[0][1]-n[1][1]
    elif n:return sp.S(0)
    mat=d[4]
    if [a[0] for a in mat]==["D","D"]:
        A*=-1/(mat[0][1]-mat[1][1])
    elif [a[0] for a in mat]==["G","M","D"]:
        g,m,V=[a[1] for a in mat]
        # G_{1/2} G_{-1/2}D=2L0D=D, and <DD>=-1/(m-V).
        A*=-R(1,2)/((g-m)**2*(g-V))
    elif mat:return sp.S(0)
    return sp.factor(A)

V=lambda z:[("c",z),("ph",z,-1),("psi",z)]
U=lambda z:[("ph",z,-1),("psi",z)]
W=lambda z:[("c",z),("ph",z,-1),("D",z)]
Wg=lambda z:[("eta",z),("ph",z,1),("D",z)] # coefficient -1/4
Wm=lambda z:[("c",z),("M",z)]           # M includes +1/2 G_-1/2
Xm=lambda z:[("ph",z,1),("G",z)]        # coefficient -1/2
Xg=lambda z:[("c",z),("xi",z+e)]
E=lambda z:[("c",z),("c",z+e),("ph",z,-2),("xi",z+f)]
assert0=lambda a:None if sp.factor(a)==0 else (_ for _ in ()).throw(AssertionError(sp.factor(a)))
inf=lambda a:sp.factor(sp.limit(a,Z,sp.oo))

# The actual exceptional field and pure and mixed cubics.
eraw=inf(sp.diff(corr([("c",0),("eta",0)]+E(Z)),e,f).subs({e:0,f:0}))
cr=inf(-R(1,4)*sp.diff(corr(E(0)+Wg(1)+W(Z)),e,f).subs({e:0,f:0}))
assert eraw==-1 and cr==-R(1,4)
# ghost PCO -1/4(e^2phi partial eta b + partial(e^2phi eta b)).
H=corr([("ph",u,2),("eta",y),("b",b)]+V(0)+V(1)+E(Z))
H=sp.diff(H,e,f).subs({e:0,f:0})
pc=inf(-R(1,4)*(2*sp.diff(H,y)+sp.diff(H,b)+sp.diff(H,u)).subs({b:p,y:p,u:p}))
assert0(pc-(1-2*p)/4)
print("stripped BPZ(c eta,xi^1) =",eraw,
      "; mixed raw cubic =",cr, "; pure raw cubic =",pc)

# Four-point vertical function; only the actual wbar picture-raised ghost
# survives in the xi pairing. Two independent horizontal contractions.
v=inf(-R(1,4)*corr([("xi",p)]+V(0)+V(x)+Wg(1)+W(Z)))
Fm=inf(-R(1,2)*corr(Xm(p)+V(0)+U(x)+Wm(1)+W(Z)))
Fg=inf(-R(1,4)*sp.diff(corr(Xg(p)+V(0)+U(x)+Wg(1)+W(Z)),e).subs(e,0))
F=sp.factor(Fm+Fg)
assert0(v-(x-1)/(4*x*(p-1)))
assert0(Fm-p*(x-p)/(4*x*x*(p-1)**2))
assert0(Fg+p*(x-1)/(4*x*x*(p-1)**2))
assert0(F+sp.diff(v,x)+1/(4*x*x))
# X(p) - dp partial xi(p); pullback includes -p' v_p.
assert0(F.subs(p,0))
assert0((F-sp.diff(v,p)).subs(p,x))
print("v =",v,"; Fmatter =",Fm,"; Fghost =",Fg,
      "; F + dv/dx =",sp.factor(F+sp.diff(v,x)))
print("both attached chi choices: zero in this fixed raised-wbar chart")

# Exact cyclic SWY B.1 local-coordinate maps and mixed sewing.
a,w,d,r,r0,q=sp.symbols("a w d r r0 q",nonzero=True)
cy=lambda z:1/(1-z)
fa=(2*w/(2*a+w),(2*a+w)/(2*a-w),(w-2*a)/(2*w))
for A,B in zip(fa,fa[1:]+fa[:1]):
    assert0(cy(A)-B)
D=R(1,2)+d
Epos=R(1,2)-d
Y=lambda z:z*(D-Epos)/(D*(z-Epos))
# sewing w3 w1'=-q at z on pure and z' on mixed vertex.
z,z1=sp.symbols("z z1")
zprime=2*q*(z-R(1,2))/(2*a*a+q*(z-R(1,2)))
assert0((-a/(z-R(1,2)))*(2*a*zprime/(2-zprime))+q)
xx=sp.factor(Y(1))
assert0(xx-8*d/(2*d+1)**2)
pp,pp0=Y(r),Y(r0)
norm=sp.factor((v.subs({x:xx,p:pp},simultaneous=True)
               -v.subs({x:xx,p:pp0},simultaneous=True))/cr)
assert0(norm-(4*d*d-1)*(r0-r)/((-2*d+2*r-1)*(-2*d+2*r0-1)))
assert0(sp.limit(norm,d,sp.oo)-(r0-r))
print("exact stitched seam ratio to cubic =",norm)

orb=lambda t:(t,cy(t),cy(cy(t)))
rbase=R(1,2); base=orb(rbase)
assert sum(base)/3==R(1,2)
# Both sections are cyclic averages, not leg weights.
# Pure S cubic = -C*pc*x_tilde^2*xi, from (2.6), A.31, CP cyclic count.
C,h,xi,RR,aa=sp.symbols("C h xi RR a",nonzero=True)
Sxi=-C*xi**2/4-C*aa*h*xi/2+RR*xi/4
saddle=sp.solve(sp.diff(Sxi,xi),xi)[0]
assert0(saddle-(RR/(2*C)-aa*h))
Seff=sp.expand(Sxi.subs(xi,saddle))
assert0(Seff-RR*RR/(16*C)+aa*h*RR/4-C*aa*aa*h*h/4)
# h^2 coefficient is separate pure quartic; not cancelled by mixed test.
print("retained xi saddle:",saddle,"; mixed exchange shift:",Seff.coeff(h,1).coeff(RR,1))

# Independent high-precision integration of the actual horizontal/vertical
# pullback, not substituting the integrated boundary value. Two interpolations
# in the interior and multiple finite stubs. PCO is always away from wbar.
mp.mp.dps=45
def mpn(vv):return mp.mpf(str(sp.N(vv,49)))
fv=sp.lambdify((x,p),F,"mpmath")
vp=sp.lambdify((x,p),sp.diff(v,p),"mpmath")
vr=sp.lambdify((x,p),v,"mpmath")
xxq=xx.subs(d,2*a*a/q)
ppq=sp.factor(pp.subs(d,2*a*a/q))
XQ=sp.lambdify((a,q),xxq,"mpmath")
DXQ=sp.lambdify((a,q),sp.diff(xxq,q),"mpmath")
PQ=sp.lambdify((a,q,r),ppq,"mpmath")
DPQ=sp.lambdify((a,q,r),sp.diff(ppq,q),"mpmath")
def sewn_pullback(A,Q,rnew,rold):
    xx_=XQ(A,Q); pn,po=PQ(A,Q,rnew),PQ(A,Q,rold)
    dx_=DXQ(A,Q)
    return (fv(xx_,pn)-fv(xx_,po))*dx_ -vp(xx_,pn)*DPQ(A,Q,rnew)+vp(xx_,po)*DPQ(A,Q,rold)
def bulk_pullback(xx_,xc,pn,po,kind):
    s=(xx_-xc)/(mp.mpf("0.6")-xc)
    if kind==1: shape,dshape=s,1
    else: shape,dshape=s*s*(3-2*s),6*s*(1-s)
    pn_=pn+(po-pn)*shape
    derivative=(po-pn)*dshape/(mp.mpf("0.6")-xc)
    return fv(xx_,pn_)-fv(xx_,po)-vp(xx_,pn_)*derivative
tol=mp.mpf("1e-22")
for choice,A in [(R(2,5),8),(R(9,20),12),(R(3,5),16)]:
    new=orb(choice)
    delta=R(1,2)-sum(new)/3
    aval=8*delta
    raw_cubic_new=sum(pc.subs(p,s) for s in new)/3
    assert0(raw_cubic_new-aval/16)
    exact_s=sp.factor(sum(norm.subs({r:rn,r0:ro,d:2*A*A})
                          for rn in new for ro in base)/9)
    integ1,integ2,heavy=mp.mpf(0),mp.mpf(0),mp.mpf(0)
    for rn_ in new:
        for ro_ in base:
            rn,ro=mpn(rn_),mpn(ro_)
            xc=XQ(mpn(A),mp.mpf(1))
            pn,po=PQ(mpn(A),mp.mpf(1),rn),PQ(mpn(A),mp.mpf(1),ro)
            # Raw vertex difference integral; overall action sign is minus.
            for kind in (1,2):
                val=mp.quad(lambda v_:bulk_pullback(v_,xc,pn,po,kind),
                            [xc,mp.mpf("0.1"),mp.mpf("0.3"),mp.mpf("0.6")])
                if kind==1: integ1+=val/9
                else: integ2+=val/9
            # Keep a tiny explicit collar cutoff. No L0=0 pole in difference.
            val=mp.quad(lambda Q:sewn_pullback(A,Q,rn,ro),
                        [mp.mpf("1e-24"),mp.mpf("0.001"),mp.mpf("0.1"),1])
            heavy+=val/9
    # ∫_vertex ΔFraw = cr * exact_s (boundary at lower end),
    # ∫_sewn ΔFraw = cr * (delta - exact_s).
    assert abs(integ1-mpn(cr*exact_s))<tol
    assert abs(integ2-integ1)<tol
    assert abs(heavy-mpn(cr*(delta-exact_s)))<tol
    # x_tilde^2=8h, two oriented-labelled orders / 2! = 1.
    # action coefficients are minus the raw horizontal integrals.
    vertex=-8*integ1; heavyS=-8*heavy
    retained=-mpn(aval)/4
    assert abs(vertex+heavyS+retained)<tol*10
    print("p0 =",choice,"alpha =",A,
          "section-induced DeltaS4(hR): vertex %.12f heavy %.12f retained %.12f total %.2e" %
          (vertex,heavyS,retained,vertex+heavyS+retained))
    assert abs(vertex+retained)>mp.mpf("1e-5") # omit sewn heavy correction
    assert abs(vertex+heavyS)>mp.mpf("0.1")    # omit retained auxiliary
print("all checks passed")
