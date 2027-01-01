import sympy as s
# Single nonzero Fourier pair, signed adjunction represented by scalar r.
r,u,v,Y,Q,Qp,C,R,j,l,w,K=s.symbols('r u v Y Q Qp C R j l w K',nonzero=True)
Gamma=lambda q:q**5+w*q**3+w**2*q
S=(r*u)**2/2-Y**2/2-Q*(r*u+Y)+Gamma(Q)+j*u+r*v*Y
S1=s.expand(S.subs(Y,r*v-Q).subs({u:C+R,v:C-R}))
assert s.expand(S1-(Q**2/2-2*r*C*Q+r**2*(C**2+R**2)+Gamma(Q)+j*(C+R)))==0
S2=s.expand(S1.subs(Q,Qp+2*r*C)+l*C)
assert s.expand(S2-(Qp**2/2-r**2*C**2+r**2*R**2+Gamma(Qp+2*r*C)+j*(C+R)+l*C))==0
j0,j1=s.symbols('j0 j1');J=j0+j1*w;Cp,Rp=s.symbols('Cp Rp')
T=s.expand(S2.subs(j,J).subs({C:Cp+(J+l)/(2*r**2),R:Rp-J/(2*r**2)},simultaneous=True))
T0=Qp**2/2-r**2*Cp**2+r**2*Rp**2+Gamma(Qp+2*r*Cp+(J+l)/r)+J*l/(2*r**2)+l**2/(4*r**2)
assert s.expand(T-T0)==0
# The j-dependent shifts have triangular determinant 1 including fluctuating w.
assert s.simplify(s.Matrix([Cp+(J+l)/(2*r**2),Rp-J/(2*r**2),w]).jacobian([Cp,Rp,w]).det())==1
# Amputating the explicit source and derivative ordinary current.
expected=J+2*r*s.diff(Gamma(Q),Q).subs(Q,Qp+2*r*Cp+J/r)
assert s.expand(2*r**2*s.diff(T,l).subs(l,0)-expected)==0
Kc,Kr=s.symbols('Kc Kr',nonzero=True)
assert s.expand((j**2/(4*Kc)-j**2/(4*Kr)).subs(Kr,Kc))==0
assert s.simplify(j**2/(4*Kc)-j**2/(4*Kr))!=0
print('Nonlinear dual scalar potential, equal-kernel charge source cancellation and amputated current: PASS')
# MZ one-form field map at leading NSNS–RR order, including finite potential.
a,A,B=s.symbols('a A B',nonzero=True); eye=s.eye(10); n,d=eye[:,0],eye[:,4]
p=A*(n+s.I*d);k=B*(n-s.I*d);P=p+k;lref=k/p.dot(k)
h=a*(eye-p*lref.T-lref*p.T);H=h/2-s.trace(h)*eye/4
assert s.simplify(H*k+2*a*k)==s.zeros(10,1)
Kmat=2*P*P.T/P.dot(P)-eye
assert s.simplify(Kmat*H*k+2*a*p)==s.zeros(10,1)
assert s.simplify((Kmat*H*k+H*k)/2+a*P)==s.zeros(10,1)
y=s.symbols('y',positive=True);phiU=-s.I;phiV=s.I;xU=xV=y
assert s.simplify(-phiU*xV-phiV*xU)==0
assert s.simplify(-y+y*phiU*phiV)==0
print('MZ physical scalar field-map contact and chiral closed coordinate cancellation: PASS')
# Additional closed rank-two special source in constrained scalar fixture.
e=s.symbols('e');Gamma=lambda q:q**3+w*q**2
S=(r*u)**2/2-Y**2/2-Q*(r*u+Y)+Gamma(Q)+j*u+r*v*Y+Y*e
res=s.expand(S.subs(Y,r*v-Q+e).subs({u:C+R,v:C-R}).subs(Q,Qp+2*r*C+e))
exp=Qp**2/2-r**2*C**2+r**2*R**2+Gamma(Qp+2*r*C+e)+(j-r*e)*(C+R)
assert s.expand(res-exp)==0
print('Closed rank-two source redefinition: PASS')
