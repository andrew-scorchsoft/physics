from q8 import *; from anomaly import *
H=sp.Rational(1,2)
FR={'5d-111':(1,[[0,0,1,0,0,0],[0,0,0,1,0,0],[0,0,0,0,1,0]]),
 '5d-111p':(1,[[H,-H,H,H,0,0],[-H,H,H,H,0,0],[H,H,H,-H,1,0]]),
 '5d-222a':(1,[[0,0,1,1,0,0],[0,0,1,-1,0,0],[1,-1,0,0,0,0]]),
 '4d-222':(2,[[0,0,0,0,1,1,0,0],[1,-1,0,0,0,0,0,0],[0,0,1,-1,0,0,0,0]])}
def Ibasis(s):
    A=sp.Matrix([list(map(sp.Rational,a)) for a in s.ax])*sp.Matrix(s.Q.tolist())
    A=A.col_join(sp.Matrix([[int(k==2*s.r+t) for k in range(s.N)] for t in range(4)]))
    return [list(v*sp.ilcm(*[x.q for x in v])) for v in A.nullspace()]
Setup.Ibasis=Ibasis
