"""D375 exact two-open tests. Python 3 and SymPy."""
from itertools import product
from sympy import (I, Matrix, Rational as R, symbols, LeviCivita, eye, zeros,
                   trace, simplify, pi, sqrt, gamma, expand, diag)
pauli = [Matrix([[0,1],[1,0]]), Matrix([[0,-I],[I,0]]),diag(1,-1)]
sig = [I*m for m in pauli] + [eye(2)]
E = [Matrix(4,4,lambda m,n: [-1,1,-1][a]*trace(sig[m].H*sig[n]*pauli[a])/(2*I))
     for a in range(3)]
assert E[2][0,1] == -1 and E[2][2,3] == 1
def dot(a,b):
    return (a.T*b)[0]

def tensor(S):
    D = S*S.T
    P = Matrix(3,3,lambda i,j: 2*(S[(j+1)%3,:]*E[i]*S[(j+2)%3,:].T)[0])
    return D,P

S = Matrix(3,4,symbols("x:12",real=True))
D,P = tensor(S)
A = trace(D)
squares = []
for j in range(3):
    a,b = (j+1)%3,(j+2)%3
    v = S[a,:].T-E[j]*S[b,:].T
    square = dot(v,v)/4
    assert expand(4*square-A+D[j,j]+P[j,j]) == 0
    squares.append(square)
assert expand(sum(squares)/3-(2*A-trace(P))/12)==0

# Non-collinear T, non-diagonal w and noncommuting positions.
w = Matrix([[1,2+I],[4-I,2+I]])
pos = [pauli[0],pauli[2]+2*pauli[1],pauli[1],pauli[0]-pauli[2]]
W = [w.T*t.T*w.conjugate() for t in pauli]
T = Matrix([trace(c) for c in W])
S2 = Matrix(3,4,lambda j,m: trace(W[j]*pos[m]).expand())
X,Y = pos[3]+I*pos[2],pos[1]-I*pos[0]
assert X*Y!=Y*X and all(t.expand()!=0 for t in T)
D2,P2 = tensor(S2)
K = sum(abs((w[1,:].conjugate()*M*w[0,:].T)[0].expand())**2 for M in (X,Y))
assert expand(4*K-trace(D2)+P2[2,2]+D2[2,2]) == 0
assert trace(P2)!=0 and P2[2,2]!=0
assert D2[2,2]+P2[2,2] != trace(D2+P2)/3
print("Fixed-axis colour and three-axis average OK. k=2 signed P =",trace(P2))

a,b = symbols("a b")
def cov(c,d,m,n):
    return a*int(c==d and m==n)+b*sum(
        LeviCivita(c,d,h)*E[h][m,n] for h in range(3))
inds = list(product(range(3),range(3),range(4),range(4)))
assert sum(cov(c,c,m,m) for c,m in product(range(3),range(4)))==12*a
assert sum(cov(*x).coeff(b)*cov(*x) for x in inds)==24*b

for z in [R(5,4),R(13,5),R(25,7)]:
    k,l = Matrix([0,0,z,I*z]),Matrix([0,0,-z,I*z])
    p = Matrix([sqrt(z*z-1),0,0,-I*z])
    q = Matrix([-sqrt(z*z-1),0,0,-I*z])
    assert k+l+p+q==zeros(4,1) and dot(p,p)==dot(q,q)==-1
    assert dot(k,k)==dot(l,l)==0 and -2*dot(k,l)==4*z*z
    e = Matrix([1,0,0,0])
    v,u = [Matrix([dot(e,M*momentum) for M in E]) for momentum in (k,l)]
    assert dot(v,v)==dot(u,u)==0 and dot(v,u)!=0
    ct = sum(cov(c,d,m,n)*v[c]*u[d]*k[m]*l[n] for c,d,m,n in inds)
    assert simplify(ct/(dot(k,l)*dot(v,u))-(a-b))==0

for count in range(3):
    hi,hj = int(count==2),int(count>=1)
    for slope in range(5):
        jets=[]
        for ni,nj in product(range(12),repeat=2):
            if ni+nj!=2*count+2*slope: continue
            if ni+2*(1-hi)!=nj+2*(1-hj): continue
            li,lj=ni+2*hi,nj+2*hj
            if abs(li-lj) <= (4 if count==1 else 0):
                jets.append((ni,nj))
        assert jets==[(2*hi+slope,2*hj+slope)]
    gravitons = 2-count
    allowed = []
    for phase,sub in product(range(3),range(2)):
        required = 8-2*gravitons-phase-2+2*count
        if required <= 8-4*gravitons+sub and 2*phase+3*sub<=4:
            allowed.append((phase,sub))
    assert allowed==[(2,0)]
print("Independent transfer, tensor sign and three singlet projections OK")

k,y,alpha,Rk = symbols("k y alpha Rk",positive=True)
C=pi**3*y
moment=lambda n: (16*k*C)**(R(n,2))*gamma(R(n+3,2))/gamma(R(3,2))
two = 2*pi**2*alpha*Rk*moment(1)/(moment(2)/3)
four = 3*2*pi**2*alpha*Rk*moment(3)/(3*(8*k*C)**2)
assert simplify(two-2*alpha*Rk/sqrt(k*y))==0
assert simplify(four-4*two)==0
assert simplify(four.subs({k:2,Rk:R(5,3)}) * 4*pi**4*R(3,2)-40*sqrt(2)*pi**4*alpha/sqrt(y))==0
print("All-charge radial and angular ratios OK")
