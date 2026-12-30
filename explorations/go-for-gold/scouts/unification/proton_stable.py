"""Both boson types (k1^2 for SU(5)-type, k2^2 for flipped-type), Majorana neutrinos, tree level, dimension six.
Checks hep-ph/0410198 ("upper bound on the proton lifetime for any GUT"), which minimised the two sets separately.
Builds explicit unitary matrices for which every two-body proton mode (pi,K,eta + antilepton) vanishes; only n -> K0 nubar survives."""
import numpy as np
from su5_floor import V
A,B=.109,.0398; An,Bn=.109,-.0443    # (ud)_R s_L and (us)_R d_L on p->K+ and n->K0 (relative sign flips for the neutron)
def complete(rows):                 # unitary matrix whose first rows are given orthonormal rows
    M=[np.array(r,complex) for r in rows]
    for e in np.eye(3):
        v=e.astype(complex)
        for r in M: v=v-r*np.vdot(r,v)
        if np.linalg.norm(v)>1e-6 and len(M)<3: M.append(v/np.linalg.norm(v))
    return np.array(M)
for rho in (0.1,1,5,20):             # rho=k1^2/k2^2, k2^2=1
    x=np.array([0,V[2,0],-V[1,0]]); x=x/np.linalg.norm(x); y=x@V     # x1=y1=0
    V41=y.copy()                      # first row of V4 = y, so z=y V4^dag=e1
    v12=V41[1]; v21=-(A/B)*(1+rho)*v12
    # second row orthogonal to first with first entry v21
    a,b=V41[1],V41[2]; n=np.array([0,-b.conj(),a.conj()]); row2=np.array([v21,0,0])+np.sqrt(1-abs(v21)**2)*n
    V4=complete([V41,row2]); z=y@V4.conj().T
    q=(V4@V.conj().T)[:,0]
    V3=np.array([[0,0,1],[1,0,0],[0,1,0]],complex)     # d^c_1 with tau: V3^{1,1}=V3^{1,2}=0
    u=V[0].conj(); # w_a = V2[a].V1* =0 for a=1,2 -> third row of V2 parallel to V[0]
    t=complete([V[0]]); V2=np.array([t[1],t[2],t[0]]); w=V2@V[0].conj()
    zV3=z@V3
    cR=rho*(x[0]*V2[:2,:2]+np.outer(w[:2],y[:2]))
    cL=rho*x[0]*V3[:2,:2]+np.outer(q[:2],zV3[:2])           # [down b, lepton a]
    N=lambda al,be: rho*y[al]*V3[be]+V4[be,al]*zV3          # (nu_l ; d_al, d^c_be)
    pi=N(0,0); Kp=A*N(1,0)+B*N(0,1); K0=An*N(1,0)+Bn*N(0,1)
    chk=max(np.abs(M@M.conj().T-np.eye(3)).max() for M in(V4,V3,V2))
    print('rho=%-4g |V4_21|=%.3f unitarity err %.0e | charged modes %.1e  pi nu %.1e  p->K+nu %.1e | n->K0 nu amp %.3e (k2^2 GeV^2)'%(rho,abs(v21),chk,max(abs(cR).max(),abs(cL).max()),np.linalg.norm(pi),np.linalg.norm(Kp),np.linalg.norm(K0)))
