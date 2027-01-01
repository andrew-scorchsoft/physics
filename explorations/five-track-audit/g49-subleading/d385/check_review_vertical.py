"""Independent check of D385 W-current meromorphic loci, rank-two coefficient,
Riemann slope and co-moving Grassmann sign; not a complete marked amplitude."""
import sympy as s
import mpmath as mp

ep,S0,S1,r0,r1,r2,n0=s.symbols('eps S0 S1 r0 r1 r2 n0', nonzero=True)
Sp=1/ep+ep*s.Symbol('sp1')
Sden=S0+ep*S1+ep**2*s.Symbol('s2')
R_u=r0+r1*ep+r2*ep**2/2
P=-Sp/Sden*(S0*R_u-S0*r0)/n0
assert s.simplify(s.limit(P,ep,0)+r1/n0)==0
assert s.simplify(s.limit((P+r1/n0)/ep,ep,0)+(r2/2-S1*r1/S0)/n0)==0
# generic spin-spurious simple zero in denominator gives double primitive pole
T,U,V,ds=s.symbols('T U V ds',nonzero=True)
P_s=-(T/(ds*ep))*(S0*U/(ds*ep)-V)/n0
assert s.simplify(s.limit(ep**2*P_s,ep,0)+S0*T*U/(n0*ds**2))==0
# neutral pair determinant and covariance expansion
N,K,C,D=s.symbols('N K C D')
Q=1/(1-ep*N)*(K+ep*C*D)
assert s.simplify(s.diff(Q,ep).subs(ep,0)-(K*N+C*D))==0

# antighost as an exterior contraction, preserving odd ∂ξ ordering.
av=s.symbols('a_v')
gens=['a','xi','v']
def canon(word):
    target=['a','v','xi']
    idx=[target.index(w) for w in word]
    inv=sum(idx[i]>idx[j] for i in range(len(idx)) for j in range(i+1,len(idx)))
    return tuple(sorted(word,key=target.index)),(-1)**inv
res={}
for k,w in enumerate(gens):
    rate={'a':av,'v':1,'xi':0}[w]
    mon,sign=canon(gens[:k]+gens[k+1:])
    res[mon]=res.get(mon,0)+(-1)**k*sign*rate
assert res[('a','xi')]==1 and res[('v','xi')]==-av

mp.mp.dps=50
for t,u,v,p,A,B in [
 (mp.mpf('.67'),mp.mpc(0,'.29'),mp.mpc(0,'.08'),mp.mpc('.17','.23'),mp.mpc('.052','.102'),mp.mpc('.058','.127')),
 (mp.mpf('1.29'),mp.mpc(0,'.4'),mp.mpc(0,'.11'),mp.mpc('.31','.19'),mp.mpc('.092','.126'),mp.mpc('.111','.141'))
]:
    tau=1j*t;q=mp.exp(-mp.pi*t)
    th=lambda n,z:mp.jtheta(n,mp.pi*z,q)
    t1p=mp.diff(lambda z:th(1,z),0)
    E=lambda z:th(1,z)/t1p
    Sz=lambda n,z:th(n,z)/(th(n,0)*E(z))
    R=lambda n,w,a:Sz(n,a-w)/Sz(n,a-v)
    x=(u-v)/2
    signs={2:-1,3:1,4:-1}
    P=lambda n,a:-R(n,p,a)*(Sz(n,p-v)*R(n,u,a)-Sz(n,p-u))/th(n,0)
    wt=lambda n:signs[n]*th(n,0)**3*th(n,x)**2
    total=lambda a:sum(wt(n)*P(n,a) for n in signs)
    slope=sum(wt(n)*Sz(n,v-p)*Sz(n,p-u)/th(n,0) for n in signs)
    assert abs(slope+th(1,x)**2*t1p**2)<mp.mpf('1e-40')
    eps=mp.mpf('1e-9')
    for n in signs:
        lim=-mp.diff(lambda a:R(n,u,a),p)/th(n,0)
        # approach p only on nonsingular compact neighborhood
        approx=(P(n,p+eps)+P(n,p-eps))/2
        assert abs(lim-approx)/max(1,abs(lim))<mp.mpf('1e-14')
        for period in (1,tau):
            assert abs(P(n,A+period)-P(n,A))<mp.mpf('1e-38')*max(1,abs(P(n,A)))
    line=mp.quad(lambda t:mp.diff(total,A+(B-A)*t)*(B-A),[0,1])
    diff=total(B)-total(A)
    assert abs(line-diff)<mp.mpf('1e-40') and abs(diff)>mp.mpf('1e-6')
print('Independent point split, removable/spurious poles, b-sign, Riemann, periods and finite fiber all PASS.')
