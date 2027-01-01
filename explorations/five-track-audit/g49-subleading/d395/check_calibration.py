import sympy as s
a,m,b,t,z,e=s.symbols('a m b t z e')
rows=[(0,0,0),(1,2,0),(1,0,2),(2,4,0),(2,2,2)]
dr=[]
for n,nb,nt in rows:
    r=z*(1+e*a*z**2)
    density=(r/z)**(5-12-4*n)*s.diff(r,z)
    ratio=density*(1+e*m*z**2)*(1+e*b*z**2)**nb*(1+e*t*z**2)**nt
    dr.append(s.expand(s.diff(ratio,e).subs(e,0)/z**2))
assert dr==[m-4*a,m-8*a+2*b,m-8*a+2*t,m-12*a+4*b,m-12*a+2*b+2*t]
L=s.Matrix([[15,-21,0,9,0]])
C=s.Matrix([[15,-s.Rational(21,2),-s.Rational(21,2),0,9]])
I=C-L
v=s.Matrix(dr)
assert s.simplify((L*v)[0]-3*(m-2*b))==0
assert s.simplify((I*v)[0]-3*(b-t))==0
assert s.simplify((C*v)[0]-3*(m-b-t))==0
assert sum(abs(x) for x in C)==45
assert sum(abs(x) for x in L)+sum(abs(x) for x in I)==84
print('Physical row calibration combinations; sharp componentwise l1 weights:',C, 'PASS')
sb,st=s.symbols('s_b s_t')
assert s.simplify((C*s.Matrix([sb+st,st,sb,0,0]))[0]-s.Rational(9,2)*(sb+st))==0
print('Closed scalar source extension PASS')
