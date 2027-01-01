"""Exact ground-state oscillator, BPZ rank, Abel and tree-generator checks.
This does not compute the quantum BV pushforward of the ghost tower.
"""
import sympy as S

def zero(x):
    assert S.cancel(x) == 0, x

# A Q-compatible truncation with 2 extra A states.
for N in (2, 3, 6, 7):
    nA, nB = N+3, N+1
    dim = nA+nB
    Q = S.zeros(dim)
    for k in range(nB):
        Q[k+2, nA+k] = -1
    assert Q*Q == S.zeros(dim)
    assert dim-2*Q.rank() == 2
    # tilde coordinates ordered dual to A,B: E then D.
    Qt = -Q.T
    assert Qt*Qt == S.zeros(dim)
    kappa = S.Symbol("kappa", nonzero=True)
    X = S.zeros(dim)
    X[0,1] = X[1,0] = kappa
    assert X.rank() == 2 and Q*X == X*Qt
    b = S.zeros(dim)
    for k in range(nB):
        b[k,nA+k] = 1
    assert b*X == S.zeros(dim)
    # Alternating b0c0 trace on the whole ground A-tower.
    tr = sum((-1)**k for k in range(nA))
    assert tr == (1 if N%2 == 0 else 0)
    print("paired cutoff N, cohomology, X rank, trace", N,2,X.rank(),tr)

# Direct occupation projector: m=1..M with filled first n.
a,j,s,t = S.symbols("a j s t", nonzero=True)
for n in range(5):
    M=13
    finite=sum((a/s)**m/a for m in range(n+1,M+1))
    zero(finite - ((a/s)**n-(a/s)**M)/(s-a))
    print("occupation",n)
    # cancellation between ghost charge and occupied Wick kernel
    zero((a/s)**n*(j/a)**n/(s-a)-(j/s)**n/(s-a))
scalar=(a+j)/(2*(s-a))
M_t=scalar*s/(s+t*j)
zero(M_t.subs(s,j)+(a+j)/(2*(a-j)*(1+t)))
zero(M_t.subs(s,0))
zero(M_t.subs(s,1/S.Symbol("v")).cancel().subs(S.Symbol("v"),0))
# independent finite sum plus tail
for N in (3,8):
    r=-t*j/s
    zero(sum(r**m for m in range(N+1))+r**(N+1)/(1-r)-s/(s+t*j))
zero(1/(1+t)-(1-t)-t**2/(1+t))
assert (1/(1+t)).subs(t,1)==S.Rational(1,2)
assert (1-t).subs(t,1)==0
assert (t**2/(1+t)).subs(t,1)==S.Rational(1,2)
# polynomial diagonal Abel commutator
f=1/(1+t)
for k in range(8):
    assert ((t*t-1)*f).subs(t,1)==0
    f=S.factor(t*S.diff(f,t))
assert S.cancel((t*t-1)/(1-t)).subs(t,1)==-2
# actual regular contour points.
r=S.Symbol("r", nonzero=True)
f=1/(1+t*r)
for k in range(5):
    zero(((t*t-1)*f).subs(t,1))
    f=S.cancel(t*S.diff(f,t))
print("whole/cohomology/contractible trace =",S.Rational(1,2),0,S.Rational(1,2))
print("eight polynomial Abel commutator tests, regular contour tests passed")

# Literal Agmon Möbius sewing germs, independent rational extraction.
z,beta,A,L,f,w,p=S.symbols("z beta A L f w p", nonzero=True)
H=1+beta**2
D=1-beta*L*f
K=beta+L*f
J=1-beta**2-2*beta*L*f
z_p=beta*(p+1)/(p-1)
w1=A*(z+beta)/(D-K*z)
w2=A*(z-beta)/(D+K*z)
zero(w1.subs(z,z_p)-2*A*beta*p/(J*p-H))
zero(w2.subs(z,z_p)-2*A*beta/(H*p-J))
p1=S.solve(w1.subs(z,z_p)-w,p)[0]
p2=S.solve(w2.subs(z,z_p)-w,p)[0]
zero(p1-H*w/(J*w-2*A*beta))
zero(p2-J/H-2*A*beta/(H*w))
zero(1/p1+2*A*beta/(H*w)-J/H)
zero(p2-2*A*beta/(H*w)-J/H)
assert p1.subs(w,0)==0
assert S.cancel(1/p2).subs(w,0)==0
aval=((S.I+beta)/(S.I-beta))
jval=((-S.I+beta)/(-S.I-beta))
zero(aval*jval-1)
zero(aval+jval-2*(1-beta**2)/H)
zero(J/H-(aval+jval)/2+2*L*beta*f/H)
# scalar finite-rank disc generator: stripped factor F times moment.
F=(aval+jval)/(aval-jval)**2
cot=(1-beta**2)/(2*beta)
zero(F*(J/H-(aval+jval)/2)-L*f*cot/2)
zero(F*(J/(2*H)-(aval+jval)/2)-(cot**2+L*f*cot)/4)
# two endpoint profile integrals, with both endpoints and the generator 1/4.
s=S.symbols("s", positive=True)
for n,expected in [(3,S.Rational(1,3)),(4,S.Rational(1,12))]:
    i=S.integrate((s-1)**2/s**(n+1),(s,1,S.oo))
    assert i==expected
    print("profile",n,"one end",i,"symmetric-generator coefficient",2*i/4,
          "measure coefficient",16*2*i/4)
print("all exact checks passed")
