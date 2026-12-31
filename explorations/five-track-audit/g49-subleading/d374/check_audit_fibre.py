"""Independent partial-fraction potentials for D374 fibre-square closure."""
import sympy as s
a,b,c,d=s.symbols('a b c d')
for k,U in [(4,0),(5,a/d**2+1/(a-d)),(6,2*a*a/d**2+2*a/d+2*d/(a-d))]:
    F=a**k/(a-d)**2
    P=s.diff(F,a)*(1/(d*d*(a-c))-1/((d-c)*a*a))+2*F*(-1/(d*d*(a-c)**2)+2/((d-c)*a**3))
    U=s.sympify(U)
    assert s.factor(P-P.xreplace({a:c,c:a})-U+U.subs(a,c))==0
print('R explicit separated potentials all pass')
# U(a) = A a²+B a+C/(a-b)²+D/(a-b); y translated to zero
rows={
(4,4):(0,0,0,0),(4,5):(0,0,0,0),(4,6):(0,0,-2*b**4,-4*b**3),
(4,7):(0,-3*b*b,-6*b**5,-15*b**4),
(5,5):(0,0,0,0),(5,6):(0,-b*b,-2*b**5,-5*b**4),
(5,7):(-2*b*b,-6*b**3,-6*b**6,-18*b**5),
(6,6):(0,-2*b**3,-2*b**6,-6*b**5),
(6,7):(-4*b**3,-12*b**4,-8*b**7,-28*b**6),
(7,7):(-6*b**4,-12*b**5,-6*b**8,-24*b**7)}
for (i,j),(A,B,C,D) in rows.items():
    G=(a**i*b**j+(a**j*b**i if i!=j else 0))/(a-b)**3
    T=lambda aa,bb:(s.diff(G,a)-4*G/a).subs({a:aa,b:bb},simultaneous=True)/aa**2
    P=(s.diff(T(a,b),b)/(b-c)-2*T(a,b)/(b-c)**2+
       s.diff(T(b,a),a)/(a-c)-2*T(b,a)/(a-c)**2)
    U=A*a*a+B*a+C/(a-b)**2+D/(a-b)
    assert s.factor(P-P.xreplace({a:c,c:a})-U+U.subs(a,c))==0
print('NS all ten explicit separated potentials pass')
