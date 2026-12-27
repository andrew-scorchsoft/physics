"""D48. Upper sums for the marked edge norms. Standard library, Python 3.9+."""
from fractions import Fraction
from math import factorial, isqrt
from pathlib import Path
import ast


# Fixed point, all upper bounds rounded upwards unless labelled lower.
Q = 10**54
L = 10**21
M = 48
A = 256    # shells per unit proper time for Y
B = 512    # angle bins
N = 2048   # shells per unit proper time for the remaining factors
R = 2048   # table points per unit Bessel argument
assert N % A == 0

def up(n, d):
    return -((-n)//d)

def atan(k):
    a = sum(Fraction((-1)**j, (2*j+1)*k**(2*j+1)) for j in range(60))
    return a, a + Fraction(1,121*k**121)

a, b = atan(5)
c, d = atan(239)
P0 = int(Q*(16*a-4*d))
P = int(Q*(16*b-4*c))+1

def exp_up(v):
    # exp(-v/Q) <= (1 + v/(Q h))^(-h).
    h = 1 << 100
    y = up(Q*Q*h, Q*h+v)
    for _ in range(100):
        y = up(y*y,Q)
    return y

def table():
    # J(z) bounds z K_1(z). It is decreasing, so use floor(z R).
    base = exp_up(Q//R)
    e = Q
    out = []
    for j in range(50*R+1):
        root = isqrt(P*Q*(4*j+3*R)//(8*R))+1
        out.append(min(L, up(e*root*L,Q*Q)))
        e = up(e*base,Q)
    return out

def weights():
    # p_m(z) = z(1-z²)²/2 * (3-z²)/(1+z²) * h(z)^(m-1)
    for j in range(B):
        b = j+1
        q = up(L*b*(B*B-j*j)**2*(3*B*B-j*j),2*B**5*(B*B+j*j))
        h = min(L,up(L*b**4*(3*B*B-j*j),B**4*(B*B+j*j)))
        row = []
        for _ in range(6):
            row.append(q)
            q = up(q*h,L)
        yield row

def angular(s, J):
    W = list(weights())
    # s in hundredths. z+1/z decreases on (0,1].
    for i in range(6*A):
        values = [J[min(50*R,i*s*R*(B*B+j*j)//(100*A*j*B))] for j in range(1,B+1)]
        yield [0] + [isqrt(sum(v*w for v,w in zip(values,row))//B)+1 for row in zip(*W)]

def coefficients(name):
    path = Path(__file__).with_name('bounds.py')
    for node in ast.parse(path.read_text(encoding='utf-8')).body:
        if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='coeff' for t in node.targets):
            line, n, d = ast.literal_eval(node.value)[name]
            return [Fraction(x)*d/n for x in line.split()]
    raise ArithmeticError('Missing coefficients')

def polynomials(name):
    a = coefficients(name)
    if len(a) > 8 or max(map(abs,a)) > 55:
        raise ArithmeticError('Tail assumption failed')
    for _ in range(M):
        yield [int(x*Q//factorial(j)) for j,x in enumerate(a)][::-1]
        a = [y-x for x,y in zip(a,a[1:]+[0])]

def amplitude(poly,v,w,lower=False):
    # Coefficients in [c,c+1]/Q. Evaluate at V in [v,w]/Q.
    lo = hi = 0
    for c in poly:
        lo = c + lo*(v if lo>=0 else w)//Q
        hi = c+1 + up(hi*(w if hi>=0 else v),Q)
    return max(0,lo,-hi) if lower else max(-lo,hi)

def certify(name,s,J):
    Y = list(angular(s,J))
    coeff = list(polynomials(name))
    C = [0]*M
    D = [0]*M
    for i in range(6*N):
        v = P0*i**4//(24*N**4)
        w = up(P*(i+1)**4,24*N**4)
        e = exp_up(v)
        j = J[min(50*R,i*2*s*R//(100*N))]
        y = Y[i*A//N]
        power = Q*Q
        for m,poly in enumerate(coeff):
            if m:
                power = up(power*3*w,100*m*Q)
            u = up(amplitude(poly,v,w)*e*(isqrt(power)+1),Q*Q)
            C[m] += u*y[min(m,6)]*(3*i*i+3*i+1)
            D[m] += u*u*j*(2*i+1)
    C = [up(z*400*P*L,3*N**3*s*Q**2*L) for z in C]
    D = [isqrt(z*300*P*L*L//(2*N*N*s*s*Q**3*L))+1 for z in D]
    # Include both tails as a single 0.000001 allowance.
    total = sum(C)+sum(D)+L//10**6
    def show(x):
        return '%.9f'%(up(x*10**9,L)/10**9)
    print(name,s,'C1, remaining C, sum D, total incl tails',*[show(x) for x in (C[1],sum(C[2:]),sum(D),total)],flush=True)
    return total

if __name__ == '__main__':
    J = table()
    for k,s,bound in [("K5",138,501),("K7",128,491)]:
        if certify(k,s,J)*1000 >= bound*L:
            raise ArithmeticError("Noise budget exceeded")
