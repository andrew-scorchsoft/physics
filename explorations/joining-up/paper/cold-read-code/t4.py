# record + extra friction: exact linear bookkeeping.  noise op R (record), E (other), symmetrised cov [[M,c],[c*,D]], commutator part [[0,F],[F*,Db]]/...
import numpy as np
rng=np.random.default_rng(4)
def feas(M,D,Db,F,c): 
    S=np.array([[M,c],[np.conj(c),D]]);K=np.array([[0,F/2],[np.conj(F)/2,Db]])
    return min(np.linalg.eigvalsh(S+K)[0],np.linalg.eigvalsh(S-K)[0])
best={0:9,1:9}
for t in range(400000):
    F=np.exp(1j*rng.uniform(0,2*np.pi)) if t%2 else 1.0
    M=np.exp(rng.uniform(-4,2));Db=np.exp(rng.uniform(-3,3));D=Db+np.exp(rng.uniform(-4,2))
    for cor in(0,1):
        c=0 if not cor else rng.choice([F/2,-F/2])*rng.uniform(.8,1.2)
        if feas(M,D,Db,F,c)>=0:
            up=M+(D-Db)+2*np.real(c)-F.imag   # Gamma-up, one species
            best[cor]=min(best[cor],up-(abs(F)-F.imag)) 
print('independent noise: min[Gup-(|F|-ImF)]',best[0],'  correlated:',best[1])
