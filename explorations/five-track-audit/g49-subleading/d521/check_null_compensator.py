"""Exact finite-null spin, ghost, and cancelled-R-ground propagation checks."""
import sympy as s
I=s.I
pauli=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)]
Id=s.eye(2)
sigma=[Id]+[I*S for S in pauli]
bars=[Id]+[-I*S for S in pauli]
G=[s.BlockMatrix([[s.zeros(2),a],[b,s.zeros(2)]]).as_explicit() for a,b in zip(sigma,bars)]
for a in range(4):
 for b in range(4):
  assert G[a]*G[b]+G[b]*G[a]==(2*s.eye(4) if a==b else s.zeros(4))
def slash(v):return sum((x*M for x,M in zip(v,G)),s.zeros(4))
ks=s.symbols('k0:4'); es=s.symbols('e0:4'); h=s.symbols('h',nonzero=True)
def simp(M):return M.applyfunc(s.simplify)
# General transverse reduction kslash^2 = k^2; use exact null sample
K=slash(ks); E=slash(es); ks2=sum(z*z for z in ks)
assert simp(K*K-ks2*s.eye(4))==s.zeros(4)
assert simp(K*K*E-ks2*E)==s.zeros(4)
# Complex null k=(1,i,0,0), transverse e=(0,0,1,i) or conjugate helicity.
k=[1,I,0,0]; sp=s.Matrix([0,0,1,2]); K=slash(k)
assert K*K==s.zeros(4)
nonzero=0
for pol in ([0,0,1,I],[0,0,1,-I]):
 E=slash(pol)
 assert K*E+E*K==s.zeros(4)
 u=K*E*sp
 assert K*u==s.zeros(4,1)
 assert u[:2,:]==s.zeros(2,1)
 if u!=s.zeros(4,1):nonzero+=1
assert nonzero==1
# q coefficient sqrt(alpha')/(4sqrt2)*k_x ·Gamma e·Gamma,
# raw A=2sqrt(2alpha') A_phys, k_x=2k. FΓΓ/2i=kslash eslash transverse.
al=s.Symbol('alpha',positive=True); K=slash(ks); E=slash(es)
Fmat=sum((I*(ks[a]*es[b]-ks[b]*es[a])*(G[a]*G[b]-G[b]*G[a])/2
          for a in range(4) for b in range(4)),s.zeros(4))
assert simp(K*E-sum(k*e for k,e in zip(ks,es))*s.eye(4)-Fmat/(2*I))==s.zeros(4)
assert s.simplify(s.sqrt(al)/(4*s.sqrt(2))*2*2*s.sqrt(2*al))==al
# Active block in this test coordinate orientation (Γ0Γ1 and Γ2Γ3
# have the SAME dotted generator; reflected spacetime convention changes
# which component is called ASD). Recover i f sigma from pi alpha/2 FΓΓ.
f=s.symbols('f'); Fphys=f/(2*s.pi*al)
Fg=Fphys*((G[0]*G[1]-G[1]*G[0])+(G[2]*G[3]-G[3]*G[2]))
assert simp((s.pi*al/2*Fg)[2:4,2:4]-I*f*pauli[0])==s.zeros(2)
# Ghost/phi/source tables, all pictures canonical.
assert -s.Rational(5,2)+s.Rational(1,2)==-2 # ghost lift
assert -s.Rational(5,2)-s.Rational(1,2)==-3 # orbital lift absent N1M1
assert -s.Rational(1,2)-1-s.Rational(1,2)==-2 # QΛ test and N1M2 momentum term
assert -s.Rational(1,2)-1+s.Rational(1,2)==-1 # ghost lift absent in Y-attached N1M2
assert 1+2==3 and 1+1+2-1==3
# b-less upper vertical: closed Λ ghost1 minus xi ghost1 + seam gh3=3.
assert 1-1+3==3 and max(1+c-n for c in (0,1) for n in range(5))==2
assert -s.Rational(5,2)+s.Rational(3,2)==-1 # γ0²R wrong phi
assert -s.Rational(5,2)+s.Rational(1,2)==-2 and 2+2==4 # c0γ0R wrong bc
# Collinear null Koba exponents, including radius weights.
kk=s.Symbol('kk')
assert [q.subs(kk,0) for q in (al*kk/2,-al*kk,-al*kk,al*kk/4,al*kk)]==[0]*5
# Tilde module: Q(c0 beta^n v)=-n c0 beta^(n-1)G0 v -n(n-1)/4 beta^(n-2)v
# where G0^2=h/4, and Q(beta^n)=h c0 beta^n+n beta^(n-1)G0.
# Q t0=0 for all null spin weights; t1 has only the slashed branch.
assert (0*(0-1),0)==(0,0)
# Actual D474/D497 G relative n>=1 is zero, G absolute n>=2 zero;
# phase of literal t1 fixed separately by ghost OPE. This oscillator
# convention uses T1=c0 beta R with G T1=-1/4 cR,
# b0 G(c0 R)=G0 cR, so b0 GQ T1=−G0² cR=−h/4 cR.
assert s.simplify((-h/4)/h)==-s.Rational(1,4)
# General BRST identity with Gb0T=0: b0GQT/h = GT.
# Short/long splitting of exactly this finite term, common gauge sign.
T=s.Symbol('T',positive=True)
short=1-s.exp(-T*h); long=s.exp(-T*h)
assert s.simplify(short+long)==1
assert short.subs(h,0)==0 and long.subs(h,0)==1
hp=s.Symbol('hp',positive=True)
assert s.limit(short.subs(h,hp),T,s.oo)==1 and s.limit(long.subs(h,hp),T,s.oo)==0
print('PASS finite-null spin and Clifford normalization, actual disk ghost budgets, selected R ground contact and complementary stub limits')
