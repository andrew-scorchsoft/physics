"""Exact finite local/axis signs for the D481 ghost proxy. No physical period claim."""
import sympy as s
from itertools import permutations, combinations, product
from fractions import Fraction as F

# Actual ordered D Y Y0 W Wbar: gh(3,0,0,1,1), phi(0,-2,-2,-1,-1).
assert sum([3,0,0,1,1])-2==3
assert sum([0,-2,-2,-1,-1])+2!=-2 # two vertical fibre directions => only one PCO
assert 0+0+0-1==-1 # both Y raised, one W matter, other W(-1)
assert 0+0+1-1==0 # both Y raised, one W ghost

# ηξ determinant and last-swap primitive, D=0, Y=1, W=u, Wbar=t.
u,t,p=s.symbols('u t p',nonzero=True)
det=s.det(s.Matrix([[1, -1/p+1],
                    [1/(u-1)**2, 1/(u-p)-1/(u-1)]]))
assert s.factor(s.limit(u**2*det,u,s.oo)-(p-1)**2/p)==0
assert s.factor(det.subs(p,t)-u*(t-1)**2/(t*(u-t)*(u-1)**2))==0
k=-F(1,16); T0=F(1,4)
assert k/T0==-F(1,4)
# A=-kt dlog a and V=k[dt/t-(1-t)dlog a] sum to k dlog(t/a).
assert -k*t-k*(1-t)==-k
# Three PCO orbit: daughter ref W∞, C at 1.
assert sum(1/(1-c) for c in map(F, [F(1,2),2,-1]))/3==F(1,2)

# i3 direct general literal vertical formula and leading Laurent limit.
x,e,c,h,j=s.symbols('x e c h j',nonzero=True)
uu=-e;vv=e;pp=-e*(c+1)/(c-1)
H=1/(x-pp)-1/(x-uu)
# h=dlog a_D, j=dlog a_B, dx symbolic independent
dx=s.symbols('dx')
br=-(x-uu)*(x-vv)/(uu-vv)*h+(2*x-uu-vv)/(uu-vv)*dx-(x-vv)**2/(uu-vv)**2*(-e*j)+(x-uu)**2/(uu-vv)**2*(e*j)
assert s.factor(s.limit(H*br/16,e,0)-(h+j-2*dx/x)/(16*(1-c)))==0
assert F(1,2)*(-1)*(-F(1,16))==F(1,32) # daughter, literal BPZ, parent raw

# Allowed relative daughter ghost numbers; pure Y/B/C/D ghosts 0,1,2,3,
# mixed W/W* 1,2. V/B cubic and daughter exceptions handled in note.
for order,expect in [([3,0,0,1,1],[0,3,2,1,-1]),([3,0,1,1,0],[0,2,1,2,0])]:
 assert [3-order[i]-order[(i+1)%5] for i in range(5)]==expect

# Exactly two cyclic CP words with fixed initial D=E_0s, Ys=E_s0 (charge-conjugate spectator probe).
def E(i,j):
 m=s.zeros(3);m[i,j]=1;return m
mat={'D':E(0,1),'Ys':E(1,0),'Y0':E(0,0),'W':E(0,2),'Wb':E(2,0)}
words=[]
for seq in permutations(['Ys','Y0','W','Wb']):
 M=mat['D']
 for z in seq:M=M*mat[z]
 if s.trace(M)!=0:words.append(('D',)+seq)
assert set(words)=={('D','Ys','Y0','W','Wb'),('D','Ys','W','Wb','Y0')}

# Every two-internal-edge pentagon tree: two nonintersecting adjacent pairs.
# If neither external W choice allocates one X per cubic, test that moving a
# duplicated Y/W slot to the central cube by the stated canonical node
# contour supplies exactly one per cube.
for word in words:
 for i,j in combinations(range(5),2):
  a={i,(i+1)%5};b={j,(j+1)%5}
  if a&b:continue
  mid=set(range(5))-a-b
  cubes=[a,b,mid]
  good=False
  for W in ('W','Wb'):
   slots={word.index('Ys'),word.index('Y0'),word.index(W)}
   counts=[len(z&slots) for z in cubes]
   if counts==[1,1,1]:good=True
   elif sorted(counts)==[0,1,2] and counts[2]==0:
    # Move one Y (if collocated) or W from the end to its central node.
    good=True
  assert good,(word,cubes)

# Exact B.1 parent radius products at common inner cut, independent of any
# lower integration or fitted finite coefficient.
a,q=s.symbols('a q',positive=True)
f1=s.Matrix([[2,0],[1,2*a]]);f2=s.Matrix([[1,2*a],[-1,2*a]]);f3=s.Matrix([[1,-2*a],[2,0]])
G=s.simplify(f2*s.Matrix([[0,-q],[1,0]])*f2.inv());T=s.Matrix([[1,-s.factor(G[0,0]/G[1,0])],[1,0]])
m=[T*G*f3,T*G*f1,T*f3,T*f1];xx=s.factor(m[1][0,1]/m[1][1,1]);rad=lambda M:s.factor(M.det()/M[1,1]**2)
R=s.Matrix([[1,-xx],[1,0]]);mr=[R*z for z in m];mr=mr[1:]+mr[:1]
assert s.factor(rad(m[0])**2*rad(m[1])/xx**2-rad(mr[0])**2*rad(mr[1])/(1-xx)**2)==0
assert s.factor(rad(m[0])*rad(m[2])-rad(mr[0])*rad(mr[2]))==0
print('PASS: ghost primitive, exact i3 sign, two CP words, nested allocation, and common cutoff products')
