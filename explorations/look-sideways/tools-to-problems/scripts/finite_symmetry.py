"""Kill test 1: how badly must a finite Hilbert space break a non-compact symmetry?

A. so(2,1) cut down to N levels (principal series, |m|<=M). The trace identity gives
      |J|^2 + |K2|^2 <= |E2||K2| + |E3||J|    (|X|^2 = Tr X^+X / N)
   with E3=[K1,K2]+iJ and E2=[J,K1]-iK2, so errors can't be small next to the generators.
B. Group version for SO(2,1): U1=exp(i h K1), U2=exp(i h K2). Exactly, U1 U2 = R(a) U1(eta) R(b).
   Measure the average (trace-norm-2) error of the cut-down version as N grows.
C. Control: the plane's rotations and translations E(2). Same truncation. This group is amenable,
   so the average error should fall to zero.
D. Lowest states only: the error there should vanish quickly. That is where the usual
   'exponentially small' estimate can still be right.
"""
import numpy as np, scipy.linalg as sl
def so21(M,s=0.7):
    m=np.arange(-M,M+1); N=len(m); J=np.diag(m).astype(complex)
    Kp=np.zeros((N,N),complex)            # K+|m> = (1/2+is+m)|m+1>, K-=K+^dagger
    for i in range(N-1): Kp[i+1,i]=0.5+1j*s+m[i]
    Km=Kp.conj().T; K1=(Kp+Km)/2; K2=(Kp-Km)/(2j)
    return J,K1,K2
n2=lambda X:np.sqrt(np.trace(X.conj().T@X).real/len(X))
com=lambda a,b:a@b-b@a
print("A. N, |E2|/|K2|, |E3|/|J|, sum rule LHS<=RHS")
for M in(10,40,160,320):
    J,K1,K2=so21(M); E3=com(K1,K2)+1j*J; E2=com(J,K1)-1j*K2
    print(2*M+1,round(n2(E2)/n2(K2),4),round(n2(E3)/n2(J),4), n2(J)**2+n2(K2)**2<=n2(E2)*n2(K2)+n2(E3)*n2(J)+1e-9)
# 2x2 matrices to find the group composition
def comp(h):
    k1=np.array([[0,1],[1,0]])/2; k2=np.array([[0,-1j],[1j,0]])/2; j=np.diag([.5,-.5])
    return k1,k2,j
def test(M,h=1.0):
    J,K1,K2=so21(M); m=np.diag(J).real
    A=sl.expm(1j*h*K1); B=sl.expm(1j*h*K2)
    C=A@B
    # fit a,b,eta using exact group: do it in the vector rep of so(2,1)
    j=np.array([[0,0,0],[0,0,-1j],[0,1j,0]]); k1=np.array([[0,1j,0],[1j,0,0],[0,0,0]]); k2=np.array([[0,0,1j],[0,0,0],[1j,0,0]])
    # choose signs so that commutators match
    assert np.allclose(com(j,k1),1j*k2) and np.allclose(com(k1,k2),-1j*j), (com(j,k1),k2,com(k1,k2),j)
    V=(sl.expm(1j*h*k1)@sl.expm(1j*h*k2)).real
    eta=np.arccosh(V[0,0])
    v=lambda e:sl.expm(1j*e*k1).real
    r=lambda a:sl.expm(1j*a*j).real
    best=None
    sg=np.sign(v(eta)[1,0])
    a0=np.arctan2(sg*V[2,0],sg*V[1,0]); b0=np.arctan2(sg*V[0,2],sg*V[0,1])
    for a in(a0,-a0):
        for b in(b0,-b0):
            e=np.abs(r(a)@v(eta)@r(b)-V).max()
            if best is None or e<best[0]: best=(e,a,b)
    assert best[0]<1e-9,best
    D=np.exp(1j*best[1]*m)[:,None]*sl.expm(1j*eta*K1)*np.exp(1j*best[2]*m)[None,:]
    X=C-D; mid=np.abs(m)<=3
    return n2(X), np.sqrt((np.abs(X[:,mid])**2).sum()/mid.sum())
print("B. N, average error of boost law (h=1), error on 7 lowest states")
for M in(10,20,40,80,160,320): print(2*M+1,*test(M))
print("C. plane control: N, average error of T1 T2 = T(1,1), lowest")
for M in(10,20,40,80,160,320):
    N=2*M+1; m=np.arange(-M,M+1); S=np.diag(np.ones(N-1),1); X=(S+S.T)/2; Y=(S-S.T)/(2j)
    A=sl.expm(1j*X);B=sl.expm(1j*Y); D=sl.expm(1j*np.sqrt(2)*(X+Y)/np.sqrt(2)); Z=A@B-D; mid=np.abs(m)<=3
    # rotation covariance is exact here because J is diagonal
    print(N,n2(Z),np.sqrt((np.abs(Z[:,mid])**2).sum()/7))
