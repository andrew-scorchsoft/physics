"""H2 blind derivation. Exact one-field-exchange Lagrangian for two slowly moving
point masses in any quadratic theory with a preferred frame, read against
L = G m1 m2/r [1 + (g+1/2)(v1^2+v2^2) - (4g+3+a1-a2)/2 v1.v2 - (1+a2)/2 (n.v1)(n.v2)]
(velocities relative to the preferred frame; semi-conservative theories).
Wave vector along z, exp(-i w t + i k z), signature (-+++), c = 1.
Checks: GR, Brans-Dicke (any coupling), khronometric gravity against Yagi et al.
1311.7144 eqs (48)-(49). Then P(X) dark energy, then cubic braiding."""
import sympy as sp
w=sp.Symbol('w',positive=True); k=sp.Integer(1); I=sp.I  # k=1; restored by dimension
names='h00 h0x h0y h0z hxx hyy hzz hxy hxz hyz pi'.split()
F={n:sp.zeros(1,11) for n in names}
for i,n in enumerate(names): F[n][i]=1
ax='xyz'
def h(i,j): return F['h'+''.join(sorted(ax[i]+ax[j]))]
def h0(i): return F['h0'+ax[i]]
dt=lambda f:-I*w*f
d=lambda i,f:(I*k*f if i==2 else 0*f)
R=range(3)
def B(a,b):  # symmetric hermitian form for the real product a*b
    ac=a.applyfunc(sp.conjugate); bc=b.applyfunc(sp.conjugate)
    return (ac.T*b+bc.T*a)/2
Z11=sp.zeros(11,11)
def S(it): return sum(it,Z11)
Kij=[[ (dt(h(i,j))-d(i,h0(j))-d(j,h0(i)))/2 for j in R] for i in R]
trK=Kij[0][0]+Kij[1][1]+Kij[2][2]
tr=h(0,0)+h(1,1)+h(2,2); n=-F['h00']/2
KK=S(B(Kij[i][j],Kij[i][j]) for i in R for j in R); K2=B(trK,trK)
div=[h(0,j)*0+d(2,h(2,j)) for j in R]
R1=d(2,d(2,h(2,2)))-d(2,d(2,tr))
R2=S(-B(d(l,h(i,j)),d(l,h(i,j)))/4 for i in R for j in R for l in R)+S(B(d(l,tr),d(l,tr))/4-B(d(l,tr),div[l])/2+B(div[l],div[l])/2 for l in R)
acc=S(B(d(i,n),d(i,n)) for i in R)
def grav(al=0,be=0,la=0):  # M^2/2 with M^2=1
    return ((1-be)*KK-(1+la)*K2+R2+B(n,R1)+al*acc)/2
pi=F['pi']; box=-dt(dt(pi))+d(2,d(2,pi))
Gam0=dt(F['h00'])/2-d(2,h0(2))+dt(tr)/2
def scalar(Z,kt,b): # Z/2 (kt pi'^2-(grad pi)^2) + braiding mix
    return Z*(kt*B(dt(pi),dt(pi))-B(d(2,pi),d(2,pi)))/2+b*(B(F['h00'],box)/2-B(dt(pi),Gam0))
rho,vx,Txx=sp.symbols('rho vx Txx',real=True)
def source(a):
    # conserved source; T0z=(w/k)rho etc; Txx=Tyy = half the transverse trace
    u=w/k; T=-rho+u**2*rho+2*Txx
    J=sp.zeros(11,1)
    J[0]=rho/2; J[1]=vx; J[3]=u*rho   # h_{mu nu}T^{mu nu}/2; vx = transverse momentum density
    J[4]=J[5]=Txx/2; J[6]=u**2*rho/2; J[8]=u*vx
    J[10]=a*T
    return J
def ppn(Q,a=0,unitary=False,drop_pi=False):
    idx=[i for i in range(11) if not(drop_pi and i==10)]
    # gauge fixing: gives numerically irrelevant extra terms because J is conserved
    gf=S(B(d(2,h(2,j))-(d(2,tr)/3 if j==2 else 0*tr),d(2,h(2,j))-(d(2,tr)/3 if j==2 else 0*tr)) for j in R)
    if not unitary: gf=gf+B(d(2,h0(2)),d(2,h0(2)))
    D=(2*Q-gf).extract(idx,idx).applyfunc(sp.expand)
    from sympy.polys.matrices import DomainMatrix
    J=source(a).extract(idx,[0]).applyfunc(sp.expand)
    # perturbation theory in w: D = D0 + w D1 + w^2 D2
    Dc=[D.applyfunc(lambda x:sp.expand(x).coeff(w,i)) for i in range(3)]
    inv=DomainMatrix.from_Matrix(Dc[0]).to_field().inv().to_Matrix().applyfunc(sp.factor)
    G1=-inv*Dc[1]*inv; G2=-inv*Dc[2]*inv+inv*Dc[1]*inv*Dc[1]*inv
    Jl=J.applyfunc(sp.conjugate)
    E=sp.expand(-(Jl.T*(inv+w*G1+w**2*G2)*J)[0])
    e=sp.Symbol('e')
    E=sp.expand(E.subs({w:e*w,vx:e*vx,Txx:e**2*Txx},simultaneous=True))
    E0=sp.factor(E.coeff(e,0)/rho**2); E2=sp.expand(E.coeff(e,2))
    cw=sp.simplify(E2.coeff(rho,2).coeff(vx,0).coeff(Txx,0)*k**2/w**2/E0)
    cv=sp.simplify(E2.coeff(vx,2)/E0); cT=sp.simplify(E2.coeff(Txx,1).coeff(rho,1)/E0)
    # rho1 rho2 -> 1+(v1^2+v2^2)/2 ; w^2->(k.v1)(k.v2); Txx rho pair: E contains both orderings,
    # cross-term coefficient per source cT/2, Txx1=(v1^2-(kv1)(kv2)/k^2)/2
    v2=sp.Rational(1,2)+cT/4; vv=cv; kk=cw-cv-cT/2
    # Fourier: khat_i khat_j -> (delta-nn)/2
    VV=vv+kk/2; NN=-kk/2
    g=sp.simplify(v2-sp.Rational(1,2)); a2=sp.simplify(-2*NN-1); a1=sp.simplify(-2*VV-4*g-3+a2)
    return dict(G=sp.simplify(E0),gamma=sp.factor(g),alpha1=sp.factor(a1),alpha2=sp.factor(a2))
if __name__=='__main__':
    print('GR',ppn(grav(),drop_pi=True))
    Z,a,kt,b,al,be,la=sp.symbols('Z a kappa b alpha beta lambda',real=True)
    r=ppn(grav()+scalar(1,1,0),a); print('Brans-Dicke',r)
    print('  gamma expected (1-A)/(1+A), A=2a^2 :',sp.simplify(r['gamma']-(1-2*a**2)/(1+2*a**2)))
    r=ppn(grav(al,be,la),unitary=True,drop_pi=True); print('khronometric',r)
    p1=4*(al-2*be)/(be-1); p2=(al-2*be)*(-be**2+be*(al-3)+al+la*(-1-3*be+2*al))/((be-1)*(la+be)*(al-2))
    print('  minus published:',sp.simplify(r['alpha1']-p1),sp.simplify(r['alpha2']-p2))
    r=ppn(grav()+scalar(1,kt,0),a); print('P(X)',r)
    r=ppn(grav()+scalar(1,kt,b),a); print('braiding',r)
    M=(grav()+scalar(1,kt,b))*2
    gf=S(B(d(2,h(2,j)),d(2,h(2,j))) for j in R)+B(d(2,h0(2)),d(2,h0(2)))
    from sympy.polys.matrices import DomainMatrix
    dd=DomainMatrix.from_Matrix((M-gf).applyfunc(sp.expand)).charpoly()[-1]
    print('braiding dispersion',sp.factor(DomainMatrix.from_Matrix((M-gf).applyfunc(sp.expand)).domain.to_sympy(dd)))
