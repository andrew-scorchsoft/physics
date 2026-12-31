"""Finite chain-map uniqueness and its failure for distinct differentials."""
import sympy as s
# Order even B_e,C_e and odd B_o,C_o.  B_e dimension 2, B_o dimension 1.
# Q identifies C_o with B_e and C_e with B_o.
A=s.Matrix([[2,1],[1,3]]); b=s.Matrix([[7]])
Ue=s.BlockMatrix([[A,s.Matrix([[3],[4]])],[s.zeros(1,2),b]]).as_explicit()
Uo=s.BlockMatrix([[b,s.Matrix([[5,6]])],[s.zeros(2,1),A]]).as_explicit()
U=s.diag(Ue,Uo)
Q=s.zeros(6); Q[3,2]=1; Q[0,4]=1; Q[1,5]=1
assert Q*Q==s.zeros(6) and Q.rank()==3
assert Q*U==U*Q and Ue.det()/Uo.det()==1
# Odd symplectic pair x,x*: Q x*=x, Q_h x*=a x.  U is canonical but changes differential.
a=s.symbols('a',positive=True)
Q0=s.Matrix([[0,1],[0,0]]); Qh=a*Q0
T=s.diag(s.sqrt(a),1/s.sqrt(a))
assert T*Q0*T.inv()==Qh
assert s.simplify(T[0,0]*T[1,1])==1
assert s.simplify(T[0,0]/T[1,1])==a
# Relative chain automorphism preserving odd symplectic form is trivial in this 1-pair example.
z=s.symbols('z',nonzero=True)
R=s.diag(z,1/z); assert s.simplify((R*Q0-Q0*R)[0,1])==z-1/z
print('Acyclic chain automorphisms have Berezinian one; distinct differentials can require variable canonical Jacobian.')
z,u,v=s.symbols('z u v', nonzero=True)
K=(1+u/z)/(z-u)
prim=(s.log(-u)-2*s.log(z-u))/z
assert s.simplify(s.diff(prim,u)-K/u)==0
phi=s.symbols('phi',real=True)
assert s.integrate(2*phi,(phi,0,s.pi))==s.pi**2
assert s.integrate(2*(s.pi-phi),(phi,0,s.pi))==s.pi**2
print('Horizontal primitive and angular non-cancellation in reciprocal coordinate cut checked.')
