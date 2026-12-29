"""Q-REFEREE script 2. (a) Einstein's action with lapse and shift REMOVED: exchange between conserved sources.
(b) A local action of elliptic fields only, with GR's 1PN limit. (c) checks of xi and of case B. (d) unequal field-stress coupling."""
import sympy as sp, numpy as np
n,r,t,g,s,la=sp.symbols('n rho tau g sigma lambda')
def ext(L,fs): return sp.expand(sp.simplify(4*L.subs(sp.solve([sp.diff(L,f) for f in fs],fs,dict=True)[0])))
GR=(1-n**2)*r**2/2+r*t
# (a) k=1,w=n. h_ij=-2psi d_ij - 2E k_ik_j(-1).. : K_ij = h_ij,t/2 ; source h_ij T_ij/2 only, T_LL=n^2 rho, T_LT=n g
P,H,V,G,B=sp.symbols('psi eps V gam B')      # h_TT-trace part: h=-2psi P_ij ; h_LL = H
KL,Kt=n*H/2,-n*P                              # K_LL and K along each transverse direction
def Lsc(lam,shift=0): KK=KL+shift; return KK**2+2*Kt**2-lam*(KK+2*Kt)**2+2*P**2
Ls=Lsc(1)+H*n**2*r/2-P*t                     # psi terms: spatial curvature +2(d psi)^2, blind to H (spatial relabelling)
print('(a) no lapse, no shift: scalar F - GR =',sp.simplify(ext(Ls,[P,H])-GR))
Lv=n**2*V**2/2+V*n*g ; print('    vector F/g^2 =',sp.simplify(ext(Lv,[V])/g**2),' (GR: -2; positive kinetic, zero stiffness)')
Lt=(n**2-1)*G**2/4+G*s/2; print('    tensor F/s^2 =',sp.factor(ext(Lt,[G])/s**2))
print('    shift kept, no lapse (gauge h_LL->isotropic):')
Ls2=(-n*P+B)**2+2*(n*P)**2-(B-3*n*P)**2+2*P**2-P*(n**2*r+t)+B*n*r
print('    scalar F - GR =',sp.simplify(ext(Ls2,[P,B])-GR))
print('    kinetic matrix of (psi,h_LL) without lapse/shift: eigenvalue signs',np.sign(np.linalg.eigvalsh(np.array(sp.hessian(Lsc(1).subs(n,1)-2*P**2,(P,H)),float))),'-> one negative-energy direction')
# (b)
f,q,AL,AT=sp.symbols('phi psi A_L A_T')
M=sp.Matrix([[sp.Rational(1,2),sp.Rational(1,2)],[sp.Rational(1,2),0]]).inv()
Le=-(sp.Matrix([[f,q]])*M*sp.Matrix([f,q]))[0]+f*r+q*(t+n**2*r)+AL**2/sp.Rational(3,2)+AL*n*r+AT**2/2+AT*g
print('(b) elliptic fields only: F - 1PN GR =',sp.simplify(ext(Le,[f,q,AL,AT])-(GR-2*g**2)),'; no poles, no waves, P=0')
# (c)
def xi(e,N=20000):
    u=2*np.pi*(np.arange(N)+.5)/N; R=1-e*np.cos(u); rd=e*np.sin(u)/R; v2=2/R-1
    return (4*rd**2/R**4*R).sum()/((8/3)*(12*v2-11*rd**2)/R**4*R).sum()
X=lambda e:e**2*(4+e**2)/(64*(1+73/24*e**2+37/96*e**4))
print('(c) xi direct/closed',[(e,xi(e)/X(e)) for e in (.088,.617,.9)],' B excess',[1.25*X(e) for e in (.0877775,.617)])
S=np.logspace(1e-5,4,200000); gs=(S**3-1)**2/(S**5*(S-1)); print('    max of g(s)',gs.max(),'needs xi*g <= 3.6*(1/3+5xi/18): max lhs',gs.max()*3/170)
rng=np.random.default_rng(0); 
# (d) scalar of strength 1/2 coupled to T_ii + lam*(field stress): monopole (1-lam)^2, charge lam*W, dipole
xiP=1.25*X(.0877775); M1,M2=1.338185,1.248868; v2=(4.925490947e-6*(M1+M2)*2*np.pi/8834.53)**(2/3)
for k in (.10,.13): # W/m = -k*(m/1.3)  per solar-mass star of 1.3
    dq=k*(M1-M2)/1.3; d=5/96*dq**2/v2; l=np.linspace(0,1,100001); ex=(1-l)**2*xiP+l**2*d
    print('(d) double pulsar, |W|/m=%.2f: dipole at lam=1 %.3g, least excess over lam %.4g (B alone %.4g)'%(k,d,ex.min(),xiP))
print('    pulsar + white dwarf, v/c=1.2e-3, lam=1: dipole/quadrupole ~',5/96*.12**2/1.44e-6)
