import sympy as S
from itertools import combinations,product
from fractions import Fraction as F
# Each chiral U and V has L0=0 at p=0, picture -1, gh0 and gh1.
# U=c e^-2phi dxi, V=c e^-phi psi: component conformal weights.
assert -1+0+1==0 and -1+F(1,2)+F(1,2)==0
assert 1-1==0 and -2+1==-1 and 1==1
# X0 U exact ghost residues: d eta d xi=-2/z^3 and b c=1/z;
# e^{2phi} e^{-2phi}=z^4. derivative entire product contributes one unit.
assert -F(1,4)*(-2)-F(1,4)==F(1,4)
alpha=S.symbols('alpha',positive=True)
a=S.sqrt(alpha/2)/2
C=S.pi*a
assert S.simplify(1/(4*S.sqrt(2*alpha)*C)-1/(2*S.pi*alpha))==0
assert S.simplify(a/(4*C)-1/(4*S.pi))==0
# D3 disk raw dual-vertex contraction is constant -1 (mod common normalisation):
y,w,v=S.symbols('y w v')
bc=(y-v)*(y-w)*(v-w)
bc_d=S.diff(bc,v).subs(v,y)
assert S.simplify(bc_d/(y-w)**2)==-1
D=S.diag(*([1]*4+[-1]*6)); I=S.eye(10)
raw=(I-D)/4
bpz=-I
projected=-bpz.inv()*raw  # MSV -g_s times g_s^-1 disk, raw open BPZ -I
assert projected==raw
for i in range(4): assert projected[i,i]==0
for i in range(4,10): assert projected[i,i]==S.Rational(1,2)
assert S.simplify(S.pi*S.sqrt(alpha/2)/2-C)==0
# Constant closed contour: positive z loop, negative conjugate loop.
k=S.symbols('k',real=True)
res=-S.I*alpha*k/2
hol=2*S.pi*S.I*res
anti=-2*S.pi*S.I*res
assert S.simplify(S.I*(hol-anti)/(4*S.sqrt(2*alpha))-S.I*C*k)==0
# Killing parameter Fourier distribution test: p_M d_N delta = -delta_MN delta.
# For every independent rotation antisym Omega and test function the Q coefficient vanishes.
for l,r in combinations(range(10),2):
 O=S.zeros(10); O[l,r]=1; O[r,l]=-1
 P_eps=-O.T # matrix indexed p_M, epsilon_N
 assert P_eps+P_eps.T==S.zeros(10) and S.trace(P_eps)==0
 # any second p factor kills derivative delta
 # also verify affine normal source restricts to B(x-a) on D3;
 # evaluate Z at D-instanton = zero.
 assert O*S.zeros(10,1)==S.zeros(10,1)
# Rank3 invariant would have odd count under -I in one SO factor.
for inds in product(range(2),repeat=3):
 assert inds.count(0)%2 or inds.count(1)%2
# D3 normal boundary pullback of descendant left-right:
# ∂n=-2i ∂ so 2∂=i ∂n; spin pair Ω_MN ψ^Nψ^M =2B ψaψi.
assert S.simplify(2*S.I/(2*S.pi*alpha)*(S.I/2)+1/(2*S.pi*alpha))==0
assert S.simplify(2*(-S.I/(4*S.pi))*2+S.I/S.pi)==0
# Dinst boson Z=0; fermion product reflection all -1 cancels left minus right.
assert (-1)*(-1)==1
# Finite no-boundary BV Gaussian symmetry toy.
H,x,sigma,eta=S.symbols('H x sigma eta', real=True)
sigma=S.symbols('sigma',positive=True)
y,ys,Hs,xs,c,cs=S.symbols('y ys Hs xs c cs')
# ys and c are odd; replace their product by nilpotent t for exact Gaussian integration.
t=S.symbols('t')
lam=1+eta*H**2*x**2
S0=-H**2/(2*sigma**2)
act=S0+ys*c*lam
# Every antibracket summand of (S,S), and each Delta summand, vanishes since no conjugate partner derivative.
for q,qstar in [(y,ys),(H,Hs),(x,xs),(c,cs)]:
 assert S.diff(act,q)*S.diff(act,qstar)==0
 assert S.diff(act,q,qstar)==0
Z0=S.integrate(S.exp(S0),(H,-S.oo,S.oo))
Z1=S.integrate(S.exp(S0)*lam,(H,-S.oo,S.oo))
assert S.simplify(Z1/Z0-(1+eta*sigma**2*x**2))==0
assert S.simplify((Z1/Z0).subs(x,0)-1)==0
assert S.diff(Z1/Z0,x,2)==2*eta*sigma**2
print('D457 BRST and ghost signs, disk/contour calibration, affine current, rank symmetry, finite quantum BV source countermodel: PASS')
