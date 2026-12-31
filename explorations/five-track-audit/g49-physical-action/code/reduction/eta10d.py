"""(i) sign of printed cross term W^c + i etabar^c [a,a]; (ii) literal 10D reduction with SWY gammas -> c_ll:c_tt:c_a."""
import numpy as np
from zm import *
# mu=1,2,3 -> i tau ; mu=4 -> 1
S=np.concatenate([sig[1:],sig[:1]]); Sb=np.concatenate([sigb[1:],sigb[:1]])
for nm,conv in (('tau',lambda t:t),('tau^T',lambda t:t.T)):
    M=np.array([[[0.5*np.trace(conv(tau[c])@(Sb[m]@S[n]-Sb[n]@S[m])/2) for n in range(4)] for m in range(4)] for c in range(3)])
    print(nm,'== +i etabar',np.allclose(M,1j*etab),' == -i etabar',np.allclose(M,-1j*etab),' +i eta',np.allclose(M,1j*eta),' -i eta',np.allclose(M,-1j*eta))
# 10D
g=[np.block([[np.zeros((2,2)),S[m]],[Sb[m],np.zeros((2,2))]]) for m in range(4)]
g5=-1j*np.eye(4)
for m in (3,0,1,2): g5=g5@g[m]
print('gamma5 literal -i g0g1g2g3 with euclid g0=1:',np.diag(g5)); g5=np.diag([1,1,-1,-1]).astype(complex)
G6=[np.block([[np.zeros((4,4)),Sig[a]],[Sib[a],np.zeros((4,4))]]) for a in range(6)]
C4=np.block([[-eh,np.zeros((2,2))],[np.zeros((2,2)),eh]])      # C^{al be}=-eps^{al be}, C_{dot dot}=-eps_{dot dot}=+eh
C6=-1j*np.block([[np.zeros((4,4)),np.eye(4)],[np.eye(4),np.zeros((4,4))]])
C10=np.kron(C4,C6); GM=[np.kron(x,np.eye(8)) for x in g]+[np.kron(g5,x) for x in G6]
for M in GM:
    X=C10@M; assert np.allclose(X,X.T) or np.allclose(X,-X.T)
print('C Gamma symmetric:',[bool(np.allclose((C10@M),(C10@M).T)) for M in GM])
# components of Psi: (psi_al, psi^{adot}) x (Lam_A (lower), Lam^A(upper))
idx=lambda s,A:s*8+A
def blk(M,s1,A1,s2,A2): return (C10@M)[np.ix_([idx(s,A) for s in s1 for A in A1],[idx(s,A) for s in s2 for A in A2])]
up=range(4,8);lo=range(4);L=(0,1);R=(2,3)
# chirality (al, upper A) + (adot, lower A)
tt=blk(GM[4],L,up,L,up); ll=blk(GM[4],R,lo,R,lo); 
Ktt=np.kron(eh,Sig[0]); Kll=np.kron(eh,Sib[0])
nz=np.abs(Ktt)>0; print('c_tt (basis th_al^A):',set(np.round((tt[nz]/Ktt[nz]),6)))
nz=np.abs(Kll)>0; ru=set(np.round((ll[nz]/Kll[nz]),6)); print('coefficient on eh_{adot bdot} lam^{adot}lam^{bdot}:',ru)
al=[blk(GM[m],L,up,R,lo) for m in range(4)]   # th_al^A  X  lam^{adot}_A
# our structure 'a': eh^{al be} a_{be ad} lam^{ad} with lam^{ad}:=eh^{ad yd}lam_yd
rat=set()
for m in range(4):
    K=np.kron(eh@S[m],np.eye(4)); nz=np.abs(K)>0; assert np.allclose(al[m][~nz],0); rat|=set(np.round(al[m][nz]/K[nz],6))
print('coefficient on eh^{al be}th_al a_{be ad} lam^{ad} (each ordering):',rat)
