"""Exact SWY A.1-A.6/(3.11)/(4.9)/(4.14) convention check.
Does not determine mixed vertex signs independently.
"""
import sympy as s
I=s.I
I2=s.eye(2); Z=s.zeros(2)
tau=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)]
sigma=[I2]+[I*p for p in tau]
bars=[I2]+[-I*p for p in tau]
def block(off,under):
    return Z.row_join(off).col_join(under.row_join(Z))
E=[block(x,y) for x,y in zip(sigma,bars)]
L=[I*E[0],*E[1:]]
g5=-I*L[0]*L[1]*L[2]*L[3]
assert g5==s.diag(1,1,-1,-1)
assert all(L[a]*L[b]+L[b]*L[a]==2*int(a==b)*(-1 if a==0 else 1)*s.eye(4) for a in range(4) for b in range(4))
# X^0 -> -i X^4; in mostly-plus, X_0 -> +i X^4.
G=[*L[1:],I*L[0]]
assert G[3]==-E[0]
assert G[0]*G[1]*G[2]*G[3]==g5
assert all(G[a]*G[b]+G[b]*G[a]==2*int(a==b)*s.eye(4) for a in range(4) for b in range(4))
# compare every generator in (3.11) with (A.6)
eta=[s.zeros(4) for _ in range(3)]; etab=[s.zeros(4) for _ in range(3)]
for c in range(3):
    j=(c+1)%3;k=(c+2)%3
    eta[c][j,k]=etab[c][j,k]=1
    eta[c][k,j]=etab[c][k,j]=-1
    eta[c][3,c]=1;eta[c][c,3]=-1
    etab[c][3,c]=-1;etab[c][c,3]=1
for a in range(4):
    for b in range(4):
        S=(G[a]*G[b]-G[b]*G[a])/2
        assert S[:2,:2]==sum((I*tau[c]*eta[c][a,b] for c in range(3)),s.zeros(2))
        assert S[2:,2:]==sum((I*tau[c]*etab[c][a,b] for c in range(3)),s.zeros(2))
print("Lorentzian Clifford mostly-plus: exact")
print("Wick lower contraction: gamma_E^4 = -gamma_E^0")
print("A.1 Lorentzian gamma5 gives diag(+1,+1,-1,-1)")
print("All 16 SO(4) generator pairs reproduce A.6 and (3.11)")
print("Caution: gamma_L^0=+i gamma_E^0 is the continuation with correct (3.11); mixed vertices are separate.")
