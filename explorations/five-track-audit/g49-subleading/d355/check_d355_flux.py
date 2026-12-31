import sympy as s
import mpmath as m
I=s.I
k=s.Matrix([1,I,0,0]); p=s.Matrix([1,-I,0,0]); e=s.Matrix([1,I,1,-I]); f=s.Matrix([-1,I,1,I]);
dot=lambda a,b:(a.T*b)[0]
assert all(s.simplify(t)==0 for t in [dot(k,k),dot(p,p),dot(k,e),dot(p,f),dot(e,f)])
D=dot(k,p)*dot(e,f)-dot(k,f)*dot(p,e); assert s.simplify(D)==4
for K,E in [(k,e),(p,f)]:
    F=K*E.T-E*K.T
    for i in range(4):
      for j in range(i+1,4):
        dual=sum(s.LeviCivita(i,j,a,b)*F[a,b]/2 for a in range(4) for b in range(4))
        assert s.simplify(F[i,j]+dual)==0
# auxiliary ghost Wick calculation before moving ξ to infinity
y,z,w=s.symbols('y z w')
a=[s.Integer(0),s.Integer(1),z,w]
V=lambda xs:s.prod(xs[i]-xs[j] for i in range(len(xs)) for j in range(i+1,len(xs)))
b=s.factor(sum((-1)**i*V(a[:i]+a[i+1:])/(y-x) for i,x in enumerate(a)))
b=s.factor(s.diff(b,w).subs(w,z)); assert s.simplify(b-z**2*(z-1)**2/(y*(y-z)**2*(y-1)))==0
Efac=-y**2*(y-1)**2*(y-z)**4/(z**2*(z-1)**2)
F=s.factor(Efac*b/(y-z)**2); assert F==-y*(y-1)
P=s.factor(-(s.diff(F,y)-2*F/(y-z))/4)
G=lambda y:(2*y-1)/4
assert s.simplify(s.limit(P,z,s.oo)-G(y))==0
l,r=s.symbols('l r'); b0=r/(r-1)
assert s.simplify(8*G(l/(l-1))*G(b0)-(b0-s.Rational(1,2))*(l+1)/(l-1))==0
# generic longitudinal/auxiliary block relation
q=s.Matrix([1,2,3]); d=dot(q,q); c=s.I/s.sqrt(2)
K=s.BlockMatrix([[d*s.eye(3),c*q],[c*q.T,s.Matrix([[-s.Rational(1,2)]])]]).as_explicit(); null=q.col_join(s.Matrix([2*c*d])); assert s.simplify(K*null)==s.zeros(4,1)
assert s.simplify(4*c*c)==-2
assert s.simplify(d*s.eye(3)+2*c*c*q*q.T-(d*s.eye(3)-q*q.T))==s.zeros(3)
# opposite normal chirality spins for mixed R, defect flips to same as λ.
from itertools import product
S=[a for a in product([-1,1],repeat=3) if sum(x<0 for x in a)%2==0]
for chir in [S,[tuple(-v for v in a) for a in S]]:
    assert not any(all(x+y==0 for x,y in zip(a,b)) for a in chir for b in chir)
# independent unequal component stubs and arbitrary cuts
m.mp.dps=45
for al,ar in [(m.mpf('2.5'),m.mpf('4.1')),(m.mpf('3.2'),m.mpf('2.8'))]:
    kap=1/(al*ar); X=lambda q:16*q*al*ar/(q+4*al*ar)**2
    Xp=lambda q:16*al*ar*(4*al*ar-q)/(q+4*al*ar)**3
    for cut in map(m.mpf,['0.23','.81','1']):
        fp=m.quad(lambda q:Xp(q)/X(q)-1/q,[0,cut])+m.log(cut)-m.log(X(cut))
        assert abs(fp+m.log(kap))<m.mpf('1e-40')
    # explicitly test displaced subtraction with positive h and compact interpolation ρ=κx
    for h in map(m.mpf,['0.00001','0.000001']):
        # ∫₀¹ (κx)^h dx/x - κ^(2h)/h
        val=(kap**h-kap**(2*h))/h
        assert abs(val+m.log(kap))<30*h
L={'g':m.log(m.mpf('2.5')),'l':m.log(m.mpf('3.4'))}; R={'g':m.log(m.mpf('4.1')),'l':m.log(m.mpf('2.7'))}
F=lambda X,Y:L[X]+R[Y]
assert abs(F('g','g')-F('g','l')-F('l','g')+F('l','l'))<m.mpf('1e-40')
print('all four-constant checks passed')
