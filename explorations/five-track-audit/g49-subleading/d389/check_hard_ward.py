import sympy as S
from itertools import permutations
I=S.I; A,B=S.Rational(1,7),S.Rational(2,5); n=S.eye(4)[:,0]; P=(A+B)*n; w=-1-(A+B)/2
Ks=[S.Matrix([1,I,0,0]),S.Matrix([1,-I,0,0]),w*S.Matrix([1,0,I,0]),w*S.Matrix([1,0,-I,0])]
Es=[S.Matrix([0,0,1,2]),S.Matrix([0,0,3,5]),S.Matrix([0,1,0,7]),S.Matrix([0,2,0,11])]
v=S.Matrix([2,3,5,7]); M=P*v.T; h=M+M.T; expand=lambda X:X.applyfunc(S.expand); wedge=lambda k,e:expand(k*e.T-e*k.T); Fs=[wedge(k,e) for k,e in zip(Ks,Es)]; dXs=[]
for k,e,F in zip(Ks,Es,Fs):
 l=k+P; assert S.expand(k.dot(k))==0 and k.dot(e)==0
 dF=wedge(l,v.dot(k)*e+P*v.dot(e)); dB=S.trace(h)*F/2-h*F-F*h; dAT=-expand(dB.T*l)/S.expand(l.dot(l)); assert expand(wedge(l,dAT)-dF)==S.zeros(4); assert expand(l.T*(dF+dB))==S.zeros(1,4); dXs.append(expand(dF-h*F)); sh=M*F+F*M.T
 for a in range(4):
  assert expand(l[a]*dF-P[a]*sh-k[a]*dF-P[a]*v.dot(k)*F)==S.zeros(4)
  for b in range(4):
   dDb=l[b]*dF-P[b]*sh; dd=l[a]*dDb-P[a]*P[b]*v.dot(k)*F-P[a]*k[b]*sh
   assert expand(dd-k[a]*k[b]*dF-(P[a]*k[b]+k[a]*P[b])*v.dot(k)*F)==S.zeros(4)
def prod(ms):
 X=S.eye(4)
 for t in ms:X=expand(X*t)
 return X
for inds in permutations(range(4)):
 V=S.trace(h)/2*S.trace(prod([Fs[i] for i in inds]))
 for t in range(4):V+=S.trace(prod([dXs[i] if t==j else Fs[i] for j,i in enumerate(inds)]))
 assert S.expand(V)==0
for a,b,c,d in ((0,1,2,3),(0,2,1,3),(0,3,1,2)):
 tr=lambda X,Y:S.trace(expand(X*Y)); V=S.trace(h)/2*tr(Fs[a],Fs[b])*tr(Fs[c],Fs[d]);V+=(tr(dXs[a],Fs[b])+tr(Fs[a],dXs[b]))*tr(Fs[c],Fs[d])+tr(Fs[a],Fs[b])*(tr(dXs[c],Fs[d])+tr(Fs[c],dXs[d]));assert S.expand(V)==0
p=A*S.Matrix([1,I]);k=B*S.Matrix([1,-I]);P=p+k;P2=S.expand(P.dot(P));W=p*k.T+k*p.T
H=S.eye(2)-P*P.T/P2
assert S.simplify(P.T*H)==S.zeros(1,2)
assert S.simplify(S.trace(W.T*H)/P2)==S.Rational(1,2)
assert S.simplify(S.trace(W.T)/P2)==1
print('Hard Maxwell legs, covariant derivatives, trace density and hostile Ward controls: PASS')
