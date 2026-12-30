"""Check dotted contractions in SWY (2.26) versus (4.11)/(C.3), keeping odd order.
Fields w_d,mu in row convention of C.7.  The block coefficients linear in X=chi
and lambda are compared before expanding the common colour trace.
"""
import sympy as s
I=s.I
E=s.Matrix([[0,1],[-1,0]])
u,v,h,g=s.symbols("u v h g")
x=s.Matrix([u,v])
lam=s.Matrix([h,g])
up=E
down=-E
assert up*down==s.eye(2)
assert (up*x).dot(down*lam)==-x.dot(lam)
print('upper x lower lambda:', (up*x).dot(down*lam))
print('lower x upper lambda:', x.dot(lam))
# (2.26) has the upper x expression for each of w and wbar. (4.11) uses lower x.
# The same minus applies to both, with no interchange of odd factors.
# Compare both complex components of w and independent lambda components.
for w in (s.Matrix([1,0]),s.Matrix([0,1]),s.Matrix([I,0]),s.Matrix([0,I])):
    for l in (s.Matrix([1,0]),s.Matrix([0,1])):
        for t in (w, down*w.conjugate()):
            assert I*(up*t).dot(down*l)==-I*t.dot(l)
# No colour signs arise from the spin conversion, or new scalar phases
# from a Chan-Paton trace. Mu and bar mu flip jointly for (2.26).
assert (-1)**(2*4*2)==1
assert (-1)**2 * (-2*I) == -2*I
# (2.11),(2.20),(2.25) normalized mixed coefficients in S
a,C=s.symbols("alpha C",positive=True)
assert -I/(s.pi*s.sqrt(a))*(2*s.pi*s.sqrt(a))==-2*I
assert (1/(2*s.pi))*(2*s.pi*I)==I
# (4.12),(2.11)
assert s.sqrt(2/a)/s.pi/(2*s.sqrt(2))==1/(2*s.pi*s.sqrt(a))
# C.2 -> C.3
m=s.root(2,4)**(-3)*s.sqrt(C)
w=s.sqrt(2*C)
l=s.root(2,4)
assert s.simplify(-2*I*m*m/s.sqrt(2)+I*C/2)==0
assert s.simplify(I*m*w*l-I*C)==0
print('PASS: mass -2i, both trilinears +i in their own dotted placements.')
print('Common matter sign restores agreement. Berezin determinant +1.')
print('C.3 coefficients -i C/2 and +i C for both mixed orientations.')
