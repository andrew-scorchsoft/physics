"""Check of the propagation bound: |[A(t),B]| <= 2 t^2 |A||B| |[H_near,H_far]| for B beyond 2r cells; spin chain, range-1 bonds."""
import numpy as np
n=7; I=np.eye(2);sx=np.array([[0,1],[1,0]],complex);sy=np.array([[0,-1j],[1j,0]]);sz=np.diag([1,-1]).astype(complex)
def op(o,i):
    r=np.eye(1)
    for j in range(n): r=np.kron(r,o if j==i else I)
    return r
S=[[op(o,i) for i in range(n)] for o in (sx,sy,sz)]
def h(i,J=1.,b=.7,g=.4): # advance at site i: field plus bond to the right; touches i,i+1
    out=b*S[0][i]+g*S[2][i]
    if i+1<n: out=out+J*S[2][i]@S[2][i+1]+.5*J*S[0][i]@S[0][i+1]
    return out
nrm=lambda M:np.linalg.norm(M,2)
k=0; A=S[0][k]; H=[h(i) for i in range(n)]
near=[i for i in range(n) if nrm(H[i]@A-A@H[i])>1e-12]; Hn=sum(H[i] for i in near); Hf=sum(H)-Hn
Phi=nrm(Hn@Hf-Hf@Hn); sup=[j for j in range(n) if any(nrm(Hn@S[o][j]-S[o][j]@Hn)>1e-12 for o in range(3))]
print("near advances",near,"touch sites",sup,"disagreement |[H_near,H_far]| = %.4f"%Phi)
w,V=np.linalg.eigh(sum(H))
print(" t    influence on first untouched site / bound(2 t^2 Phi)   lower bound on disagreement J/(2t^2)")
for t in (.1,.2,.4,.6,.8,1.,1.5):
    U=(V*np.exp(-1j*w*t))@V.conj().T; At=U.conj().T@A@U
    J=max(nrm(At@S[o][max(sup)+1]-S[o][max(sup)+1]@At) for o in range(3))
    print("%.1f  %.3e  %.3e   %.4f"%(t,J,2*t*t*Phi,J/(2*t*t))); assert J<=2*t*t*Phi
