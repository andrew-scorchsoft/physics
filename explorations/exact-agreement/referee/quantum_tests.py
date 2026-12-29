"""Referee tests of the curvature bound ||[A(t),B]|| <= 2 t^2 Phi ||A|| ||B||."""
import numpy as np
from scipy.linalg import expm
I=np.eye(2);sx=np.array([[0,1],[1,0]],complex);sy=np.array([[0,-1j],[1j,0]]);sz=np.diag([1.,-1])
def k(*a):
    o=np.eye(1)
    for m in a:o=np.kron(o,m)
    return o
nm=lambda M:np.linalg.norm(M,2); c=lambda A,B:A@B-B@A
print("sharpness: h_near=Z_k X_m, h_far=Y_m Z_B, F=i[h_near,h_far], |F|=2")
hn,hf=k(sz,sx,I),k(I,sy,sz);A,B=k(sx,I,I),k(I,I,sx);Phi=nm(c(hn,hf))
for t in(.5,.2,.1,.05,.01):
    U=expm(-1j*t*(hn+hf));C=nm(c(U.conj().T@A@U,B));print(f"  t={t}: commutator/(2 t^2 Phi)={C/(2*t*t*Phi):.4f}")
# random clock-dependent generators on 5 qubits: near acts on 0,1,2 ; far on 2,3,4 ; B on 3,4
rng=np.random.default_rng(0)
def H(n):M=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n));M=M+M.conj().T;return M/nm(M)
worst=0;n=120
for trial in range(12):
    P=[np.kron(H(8),np.eye(4)) for _ in range(3)];Q=[np.kron(np.eye(4),H(8)) for _ in range(3)]
    w=rng.uniform(.5,2,4)
    hN=lambda s,u:P[0]+np.sin(w[0]*s)*P[1]+np.cos(w[1]*u)*P[2]
    hF=lambda s,u:Q[0]+np.sin(w[2]*u)*Q[1]+np.cos(w[3]*s)*Q[2]
    dNu=lambda s,u:-w[1]*np.sin(w[1]*u)*P[2]; dFs=lambda s,u:-w[3]*np.sin(w[3]*s)*Q[2]
    curv=lambda s,u:dFs(s,u)-dNu(s,u)+1j*c(hN(s,u),hF(s,u))
    t=rng.uniform(.05,.5);U=np.eye(32,dtype=complex);d=t/n
    for j in range(n):
        s=(j+.5)*d;U=expm(-1j*d*(hN(s,s)+hF(s,s)))@U
    g=np.linspace(0,t,9);Ph=max(nm(curv(s,u)) for s in g for u in g if u<=s)
    A=np.kron(H(2),np.eye(16));B=np.kron(np.eye(8),H(4))
    worst=max(worst,nm(c(U.conj().T@A@U,B))/(2*t*t*Ph))
print("random clock-dependent generators: largest ratio (must be <=1):",round(worst,4))
