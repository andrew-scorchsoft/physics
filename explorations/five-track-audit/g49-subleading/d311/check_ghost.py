import sympy as s
L,e,d=s.symbols('L e d',positive=True)
expr=L**e/(e*(e-1))
x=s.symbols('x',real=True)
cut=s.integrate(1/d-1/(L-x),(x,0,L-d))
assert s.simplify(cut-(L/d-1-s.log(L/d)))==0
assert s.limit(expr+1/e,e,0)==-s.log(L)-1
print('PASS: disk primitive and analytic finite part')
