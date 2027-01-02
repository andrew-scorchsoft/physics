"""D534 corrected conditional D482/D506 map. No physical contour claim."""
import sympy as S
P,P3,u,d=S.symbols('P P3 u d',real=True)
a=b=-4*P;s=a+b;c=-s;e=4*P3;h=-2*e
F=S.Matrix([[1+d*s*u,d*e*u],[d*c*u,1+d*h*u]])
G=S.factor((S.Matrix([[1,-1]])*F)[0]);assert G==1-16*P*d*u
Z=F.inv()*S.Matrix([1,1]);assert S.cancel(Z[1]*F.det()-G)==0
A0=S.cancel(Z[0]/Z[1]);assert S.cancel(A0-(1-3*d*e*u)/(1+2*d*s*u))==0
assert S.diff(A0,d).subs(d,0).expand()==(-u*(2*s+3*e)).expand()
# True F3=0 graph and transported frame, not old A measure.
J=S.cancel(F[0,0]-F[0,1]*F[1,0]/F[1,1]);rescale=1-d*c*u*Z[0]
assert S.cancel(J*rescale-G)==0
# General diagonal real Hermitian-space basis and full true-centre determinant.
for k in range(1,5):
 l=S.symbols(f'l0:{k}', real=True);Nl=sum(l);D=S.diag(*[1+d*s*x for x in l]);col=S.Matrix(l);one=S.ones(k,1)
 Gdiag=D-d*c*one*col.T
 Off=[1+d*(a*l[i]+b*l[j]) for i in range(k) for j in range(i+1,k)];off2=S.sympify(S.prod(t*t for t in Off))
 det_linear=S.expand(S.diff(Gdiag.det(method='domain-ge')*off2,d).subs(d,0));assert S.expand(det_linear-(k+1)*s*Nl)==0
 rank1={l[0]:u,**{x:0 for x in l[1:]}}
 # Product of offdiagonal real factors and rank-one lemma.
 assert S.factor(Gdiag.subs(rank1).det()*off2.subs(rank1)-(1+2*d*s*u)*(1+d*a*u)**(2*(k-1)))==0
 # Numeric exact full block and tangent slice test with nonzero eigenvalues.
 vals={P:S.Rational(-7,11),P3:S.Rational(15,14),d:S.Rational(1,100),**{x:S.Rational(i+1,3) for i,x in enumerate(l)}}
 d0=D.subs(vals);col0=col.subs(vals);E=S.sympify(d*e).subs(vals);C=S.sympify(d*c).subs(vals);B=S.sympify(1+d*h*Nl).subs(vals)
 FF=d0.row_join(E*col0).col_join((C*col0.T).row_join(S.Matrix([[B]])))
 GG=Gdiag.subs(vals);ZZ=FF.inv()*S.ones(k+1,1)
 assert GG.det()==ZZ[-1]*FF.det()
 JJ=d0-E*C/B*col0*col0.T
 SS=S.eye(k)-C*ZZ[:k,0]*col0.T
 assert JJ*SS==GG
print('PASS corrected rank-one, real relative determinant, centre lift and true-D3-fixed transported frame (ranks 1−4)')
