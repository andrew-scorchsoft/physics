import sympy as s
from itertools import product
u,p,q=s.symbols('u p q',nonzero=True)
B=lambda v,z:z*z/(v*v*(v-z))
Bp=lambda v,z:1/(v-z)**2-1/v**2
R=lambda v:s.Matrix([B(v,u),Bp(v,u),B(v,1)])
E=lambda v,z:1/(v-z)**2-1/z**2
EV=lambda v:s.Matrix([E(v,1),E(v,u)])
phi=((1-p)*(1-q)*(u-p)*(u-q))**4/((1-u)**4*(p-q)**4)
PC={(False,False):phi,(True,False):s.diff(phi,p),(False,True):s.diff(phi,q),(True,True):s.diff(phi,p,q)}
ED={}
for a,b in product([False,True],repeat=2):
    ED[a,b]=s.factor(s.det(s.Matrix.hstack(s.diff(EV(p),p) if a else EV(p),s.diff(EV(q),q) if b else EV(q))))
for name,col in [('A',s.Matrix([-u,-1,-1])),('u',s.Matrix([1,0,0])),('X',s.Matrix([0,1,0]))]:
    BD={}
    for a,b in product([False,True],repeat=2):
      BD[a,b]=s.factor(s.det(s.Matrix.hstack(s.diff(R(p),p) if a else R(p),s.diff(R(q),q) if b else R(q),col)))
    terms=[]
    for a,b in product(range(3),repeat=2):
      terms.append(s.factor(PC[a==0,b==0]*ED[a==1,b==1]*BD[a==2,b==2]*2**((a==1)+(b==1))))
    out=s.factor(s.together(sum(terms))/16)
    print(name, out, flush=True)
