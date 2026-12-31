"""Kill direct bulk variations without evaluating collinear soft poles."""
from check_soft10 import project,T,s
from check_soft8 import polarise, hol
def nullrow(L,D,q,eight=False):
    L=[(0,0)]+list(L)+[(1,0),(0,1)]
    D=[(0,0)]+list(D)
    D.extend([tuple(-sum(L[r][i]*D[r][j] for r in range(4)) for j in range(2)) for i in range(2)])
    def get(w):
        D[0]=w
        if eight: return polarise(L,D,hol)
        return s.Matrix([project(L,D,[tuple(map(int,x))+(4,) for x in q.split()])])
    c,d=D[4]
    assert c*d
    return c*get((1,0))+d*get((0,1))
one=[(2,-1),(3,1),(-1,4)],[(2,2),(-1,2),(3,-2)]
two=[(-1,3),(4,-2),(2,5)],[(1,4),(2,1),(-2,3)]
a8=nullrow(*one,'',eight=True)
print('p8',a8,s.Rational(95232,a8))
q0,q1='01 12 12 12','01 12 12 13'
a=s.Matrix.vstack(nullrow(*one,q0),nullrow(*one,q1),nullrow(*two,q0))
print(a,a.det(),T*a.inv())
assert a8==-10229760 and a.det()
assert a[:2,:].col_join(T).rank()==3
assert T*a.inv()==s.Matrix([[-s.Rational(1544741954,130760468595),-s.Rational(41668654,2905788191),-s.Rational(435712,8174297085)]])

# Four- and five-leg constraints after subtracting the ordinary lower residues.
def possible(order,b,degree):
    n=len(b)
    a=s.Rational(2*order+degree-sum(b),4)
    d=order-a
    assert a.is_integer and d.is_integer
    weight=[d,d]+([degree-8] if n==5 else [])+[4-a,4-a]
    return weight==sorted(weight,reverse=True) and max(b)<=weight[0] and min(b)>=weight[-1]
for spec,degree in [(0,12),(4,8)]:
    assert not possible(8,[2]*4+[spec],degree)
    for order in (3,5):
        assert not possible(order,[2]*3+[spec],8)
assert not possible(6,[2,2,4,0],8)
assert possible(8,[2,2,4,0],8)
assert all(top+1+j!=8 for top in (0,8) for j in range(5))
# Mixed Hessian, one-legged response and normalisation.
y=s.symbols('y',positive=True)
x=s.symbols('x',real=True)
phase=s.exp(2*s.pi*(s.I*x-y))
f=phase/s.sqrt(y)
assert s.simplify(y**2*(s.diff(f,x,2)+s.diff(f,y,2))/f-2*s.pi*y-s.Rational(3,4))==0
assert s.Rational(95232,a8)/(3968*2)==-s.Rational(1,852480)
assert 3*s.sqrt(1/(16*s.pi**3*y))*s.gamma(2)/s.gamma(s.Rational(5,2))==1/(s.pi**2*s.sqrt(y))
