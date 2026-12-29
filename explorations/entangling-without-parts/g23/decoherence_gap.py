"""Theorem 1(b) needs |<response>| not to fade with the time a state has waited. Compare two agents acting on species 2
(one oscillator 'pair mode'), vacuum + one quantum: kicks linear in the field (as in G23's example) and kicks that
scatter or count what is there (as the energy density of slow matter does)."""
import numpy as np
D=30; a=np.diag(np.sqrt(np.arange(1,D)),1); n=a.T@a
def L(K,r): return K@r@K.T-.5*(K.T@K@r+r@K.T@K)
def run(Ks,T,dt=.002):
    r=np.zeros((D,D)); r[1,0]=1.                     # |psi><vac|
    for _ in range(int(T/dt)):
        k=sum(L(K,r) for K in Ks); m=r+dt/2*k; r=r+dt*sum(L(K,m) for K in Ks)
    return np.trace(a@r)
for T in (0,1,2,4):
    print("T=%d  response left: linear kicks %.3f   counting kicks %.3f (exp(-T/2)=%.3f)"%(T,run([.7*a,.7*a.T],T),run([n],T),np.exp(-T/2)))
