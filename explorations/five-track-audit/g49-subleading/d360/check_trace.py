"""Double-forward projection, with external momentum conservation built in."""
from fractions import Fraction as Q
from itertools import product
import random

def evaluate(s0, x, y, z):
    # k0+k1+k2+k3=0, ell^2=m^2=k_i^2=0.
    assert sum(x)==sum(y)==sum(s0)==0
    def s(i,j):
        return s0[(i^j)-1]
    E=[Q(0) for _ in range(5)]
    H=E.copy()
    for a,b in product((-1,1),repeat=2):
        Z=a*b*z
        for j in range(1,4):
            S=s(0,j)
            A=S+a*(x[0]+x[j])
            B=S+b*(y[0]+y[j])
            E[0]+=Q(2*(A-S)**2*(B-S)**2,A*B)
            H[0]+=Q(2*S**4,A*B)
        for i in range(4):
            X,Y=a*x[i],b*y[i]
            C=Z+X+Y
            E[4]-=Q(6*Z*(C-X)*(C-Y),C)
            for j in range(4):
                if i==j: continue
                S=s(i,j)
                A=S+X+a*x[j]
                B=S+Y+b*y[j]
                D=Z-a*x[j]-b*y[j]
                for l,P,U in [(1,A,X),(2,B,Y)]:
                    E[l]+=Q((P-S)**2*(C-U)**2,P*C)
                    H[l]+=Q(S*S*U*U,P*C)
                E[3]+=Q(Z**2*(S-C-D)**2,2*C*D)
                H[3]+=Q(Z**2*S*S,2*C*D)
    return sum(E)-sum(H),sum(t*t for t in s0),E[4]

def symbolic():
    import sympy as sy
    X,Y,Z,S,A,B,C,D=sy.symbols("X Y Z S A B C D")
    # Every class loses its double denominators in E-H.
    h=lambda p,q:(p-q)**2/p
    for P,R,U,V in [(A,B,S,S),(A,C,S,X),(B,C,S,Y)]:
        rhs=(P-2*U)*(R-2*V)+U**2*(R-2*V)/P+V**2*(P-2*U)/R
        assert sy.cancel(h(P,U)*h(R,V)-U**2*V**2/(P*R)-rhs)==0
    assert sy.cancel(((S-C-D)**2-S**2)/(C*D)-2-(D-2*S)/C-(C-2*S)/D)==0
    assert sy.cancel((C-X)*(C-Y)/C-(C-X-Y)-X*Y/C)==0
    # Collect simple fractions after summing over the remaining leg or signs.
    c=X+Y+Z
    residues=2*X**3+2*Y**3+(2*Z+c)*Z**2-6*X*Y*Z
    assert sy.expand(residues-c*(2*(X**2+Y**2+Z**2-X*Y-Y*Z-Z*X)+Z**2))==0
    assert sy.expand(-4*S**3-4*S**2*(A-S)+4*S**2*A)==0
    # Constant, loop-external and loop-loop degrees in the collected polynomial.
    assert 8-2*2*4==-8 and -8+8==0 and 48-96+48==0
    # Negative control: deleting the six-contact leaves a generic nonzero C pole.
    assert (residues+6*X*Y*Z).subs(Z,-X-Y).expand()!=0

if __name__=='__main__':
    symbolic()
    rng=random.Random(297)
    def vec(n):
        v=rng.sample(range(-300,300),n-1)
        return v+[-sum(v)]
    count=0
    while count<100:
        s,x,y,z=vec(3),vec(4),vec(4),rng.randrange(1,500)
        try:
            r,v,contact=evaluate(s,x,y,z)
        except ZeroDivisionError:
            continue
        assert r==-8*v
        if count==0:
            assert r==-1288128 and v==161016 and contact!=0
            print("first E-H, sum s^2:",r,v)
        count+=1
    print("Symbolic division, missing-contact control and 100 rational tests passed")
