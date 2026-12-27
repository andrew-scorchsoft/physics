"""Lower sums for the D48 sufficient criterion ONLY. These do not bound g below."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from d48noise import Q, L, A, B, N, R, P0, P, up, isqrt, amplitude, polynomials

def exp_down(v):
    h = 1 << 100
    y = Q-up(v,h)
    if y<0:
        raise ArithmeticError('Argument too large')
    for _ in range(100):
        y = y*y//Q
    return y

def table():
    base = exp_down(up(Q,R))
    e = Q
    out = []
    for j in range(50*R+1):
        root = isqrt(P0*Q*(4*j+3*R)//(8*R))
        out.append(min(L,e*root*L//(Q*Q)))
        e = e*base//Q
    return out+[0]

def angular(s,J):
    rows = []
    for j in range(1,B):
        b = j+1
        q = L*j*(B*B-b*b)**2*(3*B*B-b*b)//(2*B**5*(B*B+b*b))
        h = L*j**4*(3*B*B-b*b)//(B**4*(B*B+b*b))
        row = []
        for _ in range(6):
            row.append(q)
            q = q*h//L
        rows.append(row)
    for i in range(1,4*A+1):
        vals = [J[min(50*R+1,up(i*s*R*(B*B+j*j),100*A*j*B))] for j in range(1,B)]
        yield [0]+[isqrt(sum(v*w for v,w in zip(vals,row))//B) for row in zip(*rows)]

def lower(name,s,J):
    Y = list(angular(s,J))
    coeff = list(polynomials(name))[:7]
    C,D = 0,[0]*7
    for i in range(4*N):
        v = P0*i**4//(24*N**4)
        w = up(P*(i+1)**4,24*N**4)
        e = exp_down(w)
        j = J[min(50*R+1,up((i+1)*2*s*R,100*N))]
        y = Y[i*A//N]
        power = Q*Q
        for m,poly in enumerate(coeff):
            if m:
                power = power*3*v//(100*m*Q)
            u = amplitude(poly,v,w,lower=True)*e*isqrt(power)//(Q*Q)
            C += u*y[m]*(3*i*i+3*i+1)
            D[m] += u*u*j*(2*i+1)
    return C*400*P0//(3*N**3*s*Q**2)+sum(isqrt(z*300*P0*L//(2*N*N*s*s*Q**3)) for z in D)

if __name__ == '__main__':
    J = table()
    for k,s,threshold in [('K5',135,504),('K7',125,491)]:
        x = lower(k,s,J)
        print(k,s,'noise terms in sufficient test at least 0.%09d'%(x*10**9//L),flush=True)
        if 1000*x <= threshold*L:
            raise ArithmeticError('Insufficient lower bound on criterion')
