"""Independent exterior-algebra test of D368 open displacement ladder.
No imports from check_ward_asymptotic; direct polarisation and left derivatives.
"""
import math
from fractions import Fraction
import sympy as S
x=S.symbols('x0:6')
flavours=((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))
q=x[0]*x[5]-x[1]*x[4]+x[2]*x[3]
def lap(f):
    return sum(sign*S.diff(f,x[i],x[j]) for i,j,sign in ((0,5,1),(1,4,-1),(2,3,1)))

# Instead of the reported triangular recurrence directly solve the
# independent exact six-coordinate polynomial equation at each n.
def seed(n,V):
    W=sum(v*z for v,z in zip(V,x))
    pf=V[0]*V[5]-V[1]*V[4]+V[2]*V[3]
    m=n-4
    c=S.symbols('C:'+str(m//2+1))
    expr=sum(cj*pf**j*q**(j+2)*W**(m-2*j) for j,cj in enumerate(c))
    sol=S.solve(S.Poly(lap(lap(expr))-4608*math.comb(n,4)*W**m,x).coeffs(),c)
    # For null V, undetermined coefficients multiply zero; no ambiguity in expr.
    return S.expand(expr.subs(sol))

# Independent small exterior representation. A symmetric diagonal
# monomial's polarisation coefficient is inverse multinomial.
def unique_words(counts):
    length=sum(counts); word=[0]*length; counts=list(counts)
    def rec(pos):
        if pos==length:
            yield tuple(word)
        else:
            for a,v in enumerate(counts):
                if v:
                    counts[a]-=1; word[pos]=a
                    yield from rec(pos+1)
                    counts[a]+=1
    yield from rec(0)
def polarise(f,n):
    d={}; fs=math.factorial
    for counts,val in S.Poly(f,*x).terms():
        factor=Fraction(int(val.p),int(val.q))*math.prod(fs(v) for v in counts)/fs(n)
        for word in unique_words(counts):
            mask=0
            for i,a in enumerate(word):
                b,c=flavours[a]
                mask|=(1<<(4*i+b))|(1<<(4*i+c))
            assert mask not in d
            d[mask]=factor
    return d

def project(poly,n):
    # Exact generic non-proportional dotted spinors, no equal pair brackets.
    u=[2+i*i+3*i for i in range(n)]
    v=[3+2*i-i*i for i in range(n)]
    for a in range(4):
        for spinor in (u,v):
            acc={}
            for mask,value in poly.items():
                for i in range(n):
                    j=4*i+a; bit=1<<j
                    if mask&bit:
                        sign=(-1)**((mask&(bit-1)).bit_count())
                        k=mask^bit
                        acc[k]=acc.get(k,0)+sign*spinor[i]*value
            poly={k:v for k,v in acc.items() if v}
            if not poly: return {}
    return poly

rows=0
for V in ((1,0,0,0,0,0),(1,0,0,0,0,2)):
    p0=seed(4,V)
    assert p0==S.expand(192*q*q)
    assert project(polarise(p0,4),4), "base vertex unexpectedly zero"
    for n in range(5,9):
        p=seed(n,V)
        for e in range(6):
            residual=S.expand(S.diff(p,x[e])/n-V[e]*p0)
            # Check as exterior polynomial, not only its Laplacian trace.
            poly=polarise(residual,n-1)
            assert not project(poly,n-1),(V,n,e)
            rows+=1
        p0=p
        print("n =",n,"V =",V,"all six exterior soft residuals zero",flush=True)

# Deliberate failure: use uncorrected q² W² for n=6; the q³ correction matters
V=(1,0,0,0,0,2)
W=sum(v*z for v,z in zip(V,x))
bad=1152*q*q*W**2
residual=S.expand(S.diff(bad,x[0])/6-V[0]*seed(5,V))
assert project(polarise(residual,5),5)
print(rows,"full exterior soft residual checks passed; missing Pfaffian correction fails")
