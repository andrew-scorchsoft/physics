import sympy as s
from itertools import permutations
E=lambda i,j:s.eye(3)[:,i]*s.eye(3)[j,:]
ss=E(2,1); states={'s':E(1,2),'Wbar':E(2,0),'Y':E(2,2),'W':E(0,2)}
valid=[]
for p in permutations(states):
 q=ss
 for k in p:q=q*states[k]
 if s.trace(q):valid.append(p);assert s.trace(q)==1
assert set(valid)=={('s','Y','Wbar','W'),('s','Wbar','W','Y')}
a,b,c,d,t,M,U=s.symbols('a b c d t M U',real=True)
G1=M*M*(a-c)*(b-d)/((a-b)*(a-d)*(b-c)*(c-d));G2=M*M/((a-b)*(c-d))
ga=s.factor(s.limit(U*G1.subs({a:0,b:t,c:1,d:U}),U,s.oo))
go=s.factor(s.limit(U*G2.subs({a:0,b:t,c:U,d:-1}),U,s.oo))
# fictitious denominators from old raw ghost normal matter (x-z')(u'-v')
fa=s.limit(U/((0-1)*(U-t)),U,s.oo)
fo=s.limit(U/((0+1)*(U-t)),U,s.oo)
assert s.factor(ga/fa+M*M/(t*(1-t)))==0
assert s.factor(go/fo+M*M/t)==0
# normalization preserves boundary orientation in both relabels
R,T,z=s.symbols('R T z',real=True)
N_al=(R-T)*z/(R*(z-T))
N_orth=-(T-R)*z/(T*(z-R))
assert s.cancel(N_al.subs(z,R))==1 and s.cancel(N_orth.subs(z,T))==-1
# det derivative positive R>1,T<0
assert s.factor(s.diff(N_al,z))==s.factor(-T*(R-T)/(R*(z-T)**2))
assert s.factor(s.diff(N_orth,z))==s.factor(R*(T-R)/(T*(z-R)**2))
p={'s*':0,'s':1,'Wbar':1,'W':1,'Y':0}
extract=lambda word:(-1)**sum(p[k] for k in word[:word.index('Y')])
assert extract(['s*','s','Y','Wbar','W'])==extract(['s*','s','Wbar','W','Y'])==-1
assert extract(['s*','s','Y'])==-1
# Fully fused ghost stage raw regroup (D461 literal one-b vertical)
seq=['c','c','P','M','c','P','M','e','P','M','e','P','M','c','x0','b','x1']
full={'c':0,'b':1,'P':2,'x0':3,'e':4,'x1':5,'M':6};gh={'c':0,'b':1,'e':2,'x0':3,'x1':3}
def inv(seq,rank):return sum(rank[a]>rank[b] for i,a in enumerate(seq) for b in seq[i+1:])
assert inv(seq,full)==47 and inv([k for k in seq if k not in ('P','M')],gh)==5
cube=['c','c','P','M','c','P','M']
assert inv(cube,full)==3 and inv([k for k in cube if k not in ('P','M')],gh)==0
# Coefficient extraction same sign as D3 cube, omitted regroup flips ratio.
assert (-1)**((47-5)-3)*extract(['s*','s','Y','Wbar','W'])/extract(['s*','s','Y'])==-1

for Gs,sector,expected in [([2,1,0,1,1],['33','mixed','mixed','33','DD'],[]),([2,1,1,1,0],['33','DD','33','mixed','mixed'],[1])]:
 eligible=[i for i in range(5) if 3-Gs[i]-Gs[(i+1)%5]==1 and sector[i]=='DD']
 assert eligible==expected
 for i in range(5):
  if sector[i]=='mixed':
   other=2-(3-Gs[i]-Gs[(i+1)%5])
   assert other==(1 if Gs==[2,1,1,1,0] and i==4 else 0)
# exact double-NN tree: central cube nodes 0 and1, Y3 at infinity.
alpha,q1,q2,w=s.symbols('alpha q1 q2 w',positive=True)
f1=s.Matrix([[2,0],[1,2*alpha]]);f2=s.Matrix([[1,2*alpha],[-1,2*alpha]]);f3=s.Matrix([[1,-2*alpha],[2,0]])
S=lambda q:s.Matrix([[0,-q],[1,0]])
G1=f1*S(q1)*f2.adjugate();G2=f2*S(q2)*f2.adjugate()
pt=lambda mat:s.cancel(mat[0,1]/mat[1,1])
p0,p1=pt(G1*f3),pt(G1*f1);p2,p3=pt(G2*f3),pt(G2*f1)
cross=s.cancel((p0-p1)*(p2-p3)/((p0-p2)*(p1-p3)))
unit=s.cancel(cross/(q1*q2))
assert s.limit(s.limit(unit,q1,0),q2,0)!=0
for pair,q in [(p0-p1,q1),(p2-p3,q2)]:
 assert s.limit(s.cancel(pair/q),q,0)!=0
print('h CP/graded coefficient, signed matter, auxiliary/mixed ghost census and double-NN cross ratio unit PASS',s.factor(unit))
