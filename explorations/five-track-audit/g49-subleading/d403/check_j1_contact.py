#!/usr/bin/env python3
"""D403 local neutral xi-chi-chi corner. Free-field ordered Wick algebra.
No assertion of an absolute five-leg OSFT contact or physical half-order.
"""
import sympy as s

R=s.Rational
z,u,v,p,q,Z,t=s.symbols("z u v p q Z t")
e0=s.Symbol("e0")
# c,b; eta,xi; phi; neutral fermion; mixed spin. Matter pair normalizations
# are those of D402 QUARTIC, with the oriented mixed spin/twist factor -1.
sectors={"b":0,"c":0,"n":1,"x":1,"f":2,"j":3,"D":4}
def odd(f):
    return (int(f[2]) % 2) if f[0]=="f" else 1
def gh(fs):
    r=s.S.One
    for i,a in enumerate(fs):
        for b in fs[i+1:]:
            r*=(a[1]-b[1])**(1 if a[0]==b[0] else -1)
    return r
def wick(fs):
    fs=[("x",e0)]+[tuple([f[0],s.sympify(f[1])]+list(f[2:])) for f in fs]
    if sum(f[0]=="c" for f in fs)-sum(f[0]=="b" for f in fs)!=3: return s.S.Zero
    if sum(f[0]=="x" for f in fs)-sum(f[0]=="n" for f in fs)!=1: return s.S.Zero
    if sum(f[2] for f in fs if f[0]=="f")!=-2:return s.S.Zero
    if sum(f[0]=="j" for f in fs) not in (0,2): return s.S.Zero
    if sum(f[0]=="D" for f in fs) not in (0,2): return s.S.Zero
    sign=(-1)**sum(odd(a)*odd(b) for i,a in enumerate(fs) for b in fs[i+1:] if sectors[a[0]]>sectors[b[0]])
    bc=[a for a in fs if sectors[a[0]]==0]
    xn=[a for a in fs if sectors[a[0]]==1]
    ph=[a for a in fs if a[0]=="f"]
    j=[a for a in fs if a[0]=="j"]
    D=[a for a in fs if a[0]=="D"]
    ans=sign*gh(bc)*gh(xn)
    for i,a in enumerate(ph):
        for b in ph[i+1:]: ans*=(a[1]-b[1])**(-a[2]*b[2])
    if j: ans/=j[0][1]-j[1][1]
    if D: ans/=-D[0][1]+D[1][1]
    return s.factor(ans)
counter=0
def dvar():
    global counter
    counter+=1
    return s.Symbol("d%d"%counter)
def E(a):
    d,f=dvar(),dvar()
    return [(1,[("c",a),("c",a+d),("f",a,-2),("x",a+f)],[d,f])]
def A(a):
    return [(1,[("c",a),("n",a)],[])]
def U(a,j="j"): return [(1,[("c",a),("f",a,-1),(j,a)],[])]
def Ug(a,j="j"): return [(-R(1,4),[("n",a),("f",a,1),(j,a)],[])]
def xi(a):return [(1,[("x",a)],[])]
def Xg(a):
    d,e,f=dvar(),dvar(),dvar()
    return [(1,[("c",a),("x",a+f)],[f]),
        (-R(1,4),[("f",a,2),("n",a+d),("b",a)],[d]),
        (-R(1,4),[("f",a+e,2),("n",a+e),("b",a+e)],[e])]
def b(a):return [(1,[("b",a)],[])]
def corr(*ops):
    def rec(i,co,fs,ds):
        if i<len(ops):
            return sum(rec(i+1,co*c,fs+f,ds+d) for c,f,d in ops[i])
        ans=wick(fs)
        for d in ds: ans=s.factor(s.diff(ans,d).subs(d,0))
        return co*ans
    return s.factor(rec(0,s.S.One,[],[]))
def inf(f):return s.factor(s.limit(f,Z,s.oo))
def eq(a,b=0): assert s.factor(a-b)==0,(a,b)
def at_b(f,r,tangent):return s.factor(s.residue(f,z,r)*tangent)

# Lower neutral cubic and BPZ anchor. Two orientations differ.
ga=inf(corr(E(0),Ug(1),U(Z)))
gb=inf(corr(E(0),U(1),Ug(Z)))
print("neutral cubic raw:",ga,gb)
eq(ga,-gb); eq(ga**2,R(1,16))
mixed=inf(corr(E(0),Ug(1,"D"),U(Z,"D")))
eq(mixed,-ga)
pairing=inf(corr(E(0),A(Z)))
print("E,A raw pairing",pairing,"mixed cubic",mixed)
assert abs(pairing)==1

# Lower neutral 4-point: E at 0, root E at infinity, χ at 1 and t.
# The both-raised chart with the xi radius antighosts must have no
# position term. Compute from the full Wick expression, not a residue
# imported from D390. The two radius tangents are defined as in its
# local oriented strip, -z*d(a) and -z*d(tau+a').
def strip(ops,pts):
    W=corr(b(z),*ops)
    da=-s.residue(z*W,z,0)
    db=da-sum(s.residue(z*W,z,x) for x in pts)
    return inf(da),inf(db),inf(s.residue(W,z,t)*t)
ra,rb,pos=strip([E(0),Ug(1),Ug(t),E(Z)],[1,t])
eq(ra,rb); eq(pos)
G=(t+1)/(t-1)
eq(ra**2,G**2/256)
print("lower both-raised:",ra,rb,pos)
# With one separated PCO the only allowed branches are b-eta-exp(2phi)
# (matter e^phi would give insufficient background phi charge).
sa,sb,pos2=strip([E(0),U(1),Xg(p),Ug(t),E(Z)],[1,p,t])
eq(pos2)
V1=t/(t-1)+t/(p*(p-t))
V2=1/(t-1)+p**2/(p-t)
eq((sa-ra)/(ra/G),-2*V2)
eq((sb-rb)/(ra/G),-2*V1)
print("lower separated PCO radius correction:",s.factor(sa-ra),s.factor(sb-rb))
# Lower on-shell-looking vertical wall is absent by phi-charge, but Q E
# must not be dropped (Q E=-A/2). Evaluate the defect in each orientation:
assert corr(b(z),E(0),xi(p),U(1),Ug(t),E(Z))==0
# Here only the remaining raised-chi ghost (+1) would leave phi charge
# -2 after Q E; b at E radius gives a nonzero one-form.
Qa=inf(corr(b(z),A(0),xi(p),U(1),Ug(t),E(Z)))
Qb=inf(corr(b(z),E(0),xi(p),U(1),Ug(t),A(Z)))
# crossing p=1 difference removes large-Hilbert-space constant.
Qa=s.factor(Qa-Qa.subs(p,1));Qb=s.factor(Qb-Qb.subs(p,1))
# compute radii in 2-strip variables as above.
def radii(W,pts):
    da=-s.residue(z*W,z,0)
    db=da-sum(s.residue(z*W,z,x) for x in pts)
    return s.factor(da),s.factor(db)
rqa=radii(Qa,[1,t]);rqb=radii(Qb,[1,t])
print("lower Q(E) defects before -1/2:",rqa,rqb)
assert any(rqa) and any(rqb)
# The sum of the Q variations (same relative sign of odd E's after
# intervening odd E/chi/xi placements has to be fixed by the chosen
# orientation). Check the actual kernels rather than assume vanishing.
assert set(s.factor(x/(V1 if i==1 else V2)) for i,x in enumerate(rqa) if x).issubset({R(1,4),-R(1,4)})

# Include a genuine five-point Q E insertion with the other mixed state
# ghost-raised. phi charge forces X(q)=c dxi, since the original A has
# eta and the separated xi(p) alone cannot absorb both eta's.
def Xc(a):
    d=dvar()
    return [(1,[("c",a),("x",a+d)],[d])]
def U_int(a):
    return [(1,[("f",a,-1),("j",a)],[])]
# The raw two position antighosts remove χ c's (the ordered signs are
# obtained by the two b-first Wick contractions separately below).
# At positions u,v, q distinct, no coordinate b0 on A0 contributes.
F=inf(corr(A(0),xi(p),U_int(u),Xc(q),U_int(v),Ug(1,"D"),U(Z,"D")))
print("five-point Q(E) vertical kernel without b sign:",F)
# p=0 is forbidden by Q(E) eta pole, so choose r instead (not a
# collision or coincident BRST/vertical insertion).
r=s.Symbol("r")
Fr=s.factor(F-F.subs(p,r))
# Cross-check using full b's before the fixed exterior order. The
# b's remain separated until taking their simple residues.
z2=s.Symbol("z2")
full=corr(b(z),b(z2),A(0),xi(p),U(u),Xc(q),U(v),Ug(1,"D"),U(Z,"D"))
# Simple poles at each χ: take double residues by factor limits.
red=inf(s.factor((full*(z-u)*(z2-v)).cancel()).subs({z:u,z2:v}))
sign=s.factor(red/F)
assert abs(sign)==1
print("five-point Q(E) kernel b-first sign:",sign)
# Remove the arbitrary xi zero mode by the vertical difference.
D=s.factor(red-red.subs(p,r))
assert e0 not in D.free_symbols
rho,k,k0,l=s.symbols("rho k k0 l")
sc={u:rho,v:t*rho,p:k*rho,r:k0*rho,q:l*rho}
scaled=s.factor((rho*D).subs(sc))
logres=s.factor(s.limit(rho*scaled,rho,0))
eq(logres,(k-k0)*(l*l-k*k0)/(4*k*k0*l*(t-1)**2))
print("uncorrelated Q(E) log residue:",logres)
# Actual lower ghost projection (root A at infinity). The two b
# contractions are represented by the two integrated chi operators.
L=inf(corr(A(0),xi(k),U_int(1),Xc(l),U_int(t),A(Z)))
Ld=s.factor(L-L.subs(k,k0))
eq(logres,-mixed*Ld)
print("independent neutral lower ghost overlap:",Ld)
# The second moving PCO now has its own vertical -d xi. This is NOT
# killed by phi-charge once QE has been inserted. In the b-first
# orientation the resulting form has the same sign as contracting
# a second b on the c inside Xc(q), tested directly.
def dx(a):
    d=dvar()
    return [(1,[("x",a+d)],[d])]
def oneb(reverse=False):
    Wg=Ug(Z,"D") if reverse else Ug(1,"D")
    W=U(1,"D") if reverse else U(Z,"D")
    form=inf(corr(b(z),A(0),xi(p),U(u),dx(q),U(v),Wg,W))
    return [s.factor(s.residue(form,z,x)) for x in [u,v]]
H=oneb()
for x,g in zip([u,v],H):
    redq=inf(s.factor((full*(z-x)*(z2-q)).cancel()).subs({z:x,z2:q}))
    eq(redq,g)
Hu,Hv=[s.factor(g-g.subs(p,r)) for g in H]
eq(Hu,-v*D/q);eq(Hv,u*D/q)
# In chart one the full differential is D with the full tangent, i.e.
# D(du-u dq/q)∧(dv-v dq/q), including both vertical tangents.
# This vanishes exactly on q=l(t) rho, independent of t-profile.
lp=s.Symbol("lp")
mat=s.Matrix([[0,-rho*lp/l],[0,rho*(1-t*lp/l)]])
eq(mat.det())
# Actual reversed raised-leg chart, not a relabelled answer.
Drev=-inf(corr(A(0),xi(p),U_int(u),Xc(q),U_int(v),Ug(Z,"D"),U(1,"D")))
Drev=s.factor(Drev-Drev.subs(p,r))
Hrev=[s.factor(g-g.subs(p,r)) for g in oneb(True)]
eq(Hrev[0],-v*(v-1)*Drev/(q*(q-1)))
eq(Hrev[1],u*(u-1)*Drev/(q*(q-1)))
T=lambda x:x/(x-1)
M={x:T(x) for x in [p,q,r,u,v]}
pull=lambda F,x,y:s.factor(F.subs(M,simultaneous=True)*s.diff(T(x),x)*s.diff(T(y),y))
eq(pull(Drev,u,v),D)
eq(pull(Hrev[0],u,q),Hu)
eq(pull(Hrev[1],v,q),Hv)
print("Q(E) moved-PCO form: lower log residue and both reversed-chart tangents match.")
# Deliberately omitting the q vertical term produces a nonzero signed
# log in two charts. Example k=2,k0=3,l=4 gives -5/(48(t-1)^2).
eq(logres.subs({k:2,k0:3,l:4}),-R(5,48)/(t-1)**2)
# Bounded imperfect transport q=ρ(l+ρ*a), no spurious log on compact
# shape chart; remaining finite collar correction scales with eps.
aq=s.Symbol("aq")
diffq=q.subs(q,rho*(l+rho*aq))
det=s.factor(s.Matrix([[1-rho*s.diff(diffq,rho)/diffq,0],
                        [t-t*rho*s.diff(diffq,rho)/diffq,rho]]).det())
eq(det,-aq*rho*rho/(l+aq*rho))
Ds=s.factor(D.subs({u:rho,v:t*rho,p:k*rho,r:k0*rho,q:diffq}))
assert s.limit(rho*det*Ds,rho,0)==0

# Whole horizontal radius form in two charts. In sewn coordinates the
# correlated scale derivative, not only the radius-boundary primitive,
# kills the 1/rho pole, even for an arbitrary shape-dependent radius.
S,dsr,dst=s.symbols("S dsr dst")
# dσ=dsr*dρ+dst*dt. u=ρ, v=tρ.
Jmat=s.Matrix([[1-rho*dsr,-rho*dst],[t-t*rho*dsr,rho-t*rho*dst]])
dens=s.factor(Jmat.det()/((1-t)*rho)**2)
eq(dens,(1-rho*dsr)/(rho*(1-t)**2))
# Reversed map T(x)=x/(x-1), actual pulled-back radius derivative scalar.
U,V=u/(u-1),v/(v-1)
gx=V*(1-V)/(U-V)**2*s.diff(U,u)
gy=-U*(1-U)/(U-V)**2*s.diff(V,v)
eq(gx,v/(u-v)**2);eq(gy,-u/(u-v)**2)
# Whole position-position denominator transforms exactly as well.
eq(s.diff(U,u)*s.diff(V,v)/(U-V)**2,1/(u-v)**2)
# two concrete profiles & cuts, with bounded ∂ρ residual and exact
# signed endpoint integral; shape-dependent s(t) never contributes.
for ss,qq,rr in [(t*t,1+t, rho*(t-1)**2),
                  (s.log(t),t*t+1,rho**2*(t-1)**2)]:
    rho0=s.Symbol("eps",positive=True)/qq
    corrected=s.factor(dens.subs({dsr:1/rho+s.diff(rr,rho),dst:s.diff(ss+rr,t)}))
    eq(corrected,-s.diff(rr,rho)/(1-t)**2)
    val=s.integrate(s.integrate(corrected,(rho,0,rho0)),(t,2,3))
    assert s.limit(val,s.Symbol("eps",positive=True),0)==0
    print("sewn radius finite collar correction",val)
print("D403 J1 corner local checks pass; absolute matched J1 not computed.")

# A finite, sharp-but-common ratio transition is more discriminating
# than a homogeneous radius collar. q=ρ*l(ρ/eps), so the determinant
# is -ρ² l'(ρ/eps)/(eps*l). The limit retains an actual signed finite
# contribution, independently computable from the lower ghost overlap.
endpoint_primitive=-(k-k0)*(l+k*k0/l)/(4*k*k0*(t-1)**2)
eq(s.diff(endpoint_primitive,l),-logres/l)
eq(-logres/l,mixed*Ld/l)
end=s.factor((endpoint_primitive.subs(l,5)-endpoint_primitive.subs(l,4)).subs({k:2,k0:3}))
eq(end,R(7,240)/(t-1)**2)
target=s.integrate(end,(t,6,7))
eq(target,R(7,7200))
# Integrate actual finite-redshift D over two different transitions,
# without replacing it by its leading Laurent term. Compare to the
# independently evaluated lower face; no fitted subtraction.
import mpmath as mp
mp.mp.dps=35
fn=s.lambdify((u,v,p,r,q),D,"mpmath")
for shape in [lambda x:(4+x-1,mp.mpf(1)),
              lambda x:(4+3*(x-1)**2-2*(x-1)**3,6*(x-1)*(2-x))]:
    errs=[]
    for eps in [mp.mpf("1e-3"),mp.mpf("1e-5"),mp.mpf("1e-7")]:
        def fun(x,t_):
            rr=eps*x; lx,lp=shape(x)
            return fn(rr,rr*t_,2*rr,3*rr,rr*lx)*(-rr*rr*lp/lx)
        num=mp.quad(lambda x:mp.quad(lambda t_:fun(x,t_),[6,7]),[1,2])
        errs.append(abs(num-mp.mpf(7)/7200))
    assert errs[-1]<mp.mpf("1e-8") and errs[-1]<errs[0]/1000
    print("finite sharp ratio transition",mp.nstr(num,16),"lower endpoint",mp.nstr(mp.mpf(7)/7200,16))
print("Finite common ratio-transition diagnostic passes in both charts by the exact 2-form pullback.")
