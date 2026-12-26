"""Evidence per run, in bits, when each pair suffers a Pauli error with chance p and the measuring circuits are perfect.
Clifford game: error-tolerant rule of Corollary F3, a proved floor. CHSH: exact evidence rate for the same noisy pairs. Prints p, n, [bits, m, t, win chance, classical chance], CHSH bits."""
import sys, math
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from clifford import eps_bound
def kl(w,o): 
    if w<=o: return 0
    return w*math.log2(w/o)+((1-w)*math.log2((1-w)/(1-o)) if w<1 else 0)
def cliff(n,p):
    best=(0,)
    for m in range(1,n):
        om=2.**-m+(1-2.**-m)*eps_bound(n-m+1)
        for t in range(0,8):
            K=sum(math.comb(n,i)*3**i for i in range(t+1)); o=K*om
            if o>=1: break
            w=sum(math.comb(n,i)*p**i*(1-p)**(n-i) for i in range(t+1))
            b=kl(w,o)
            if b>best[0]: best=(b,m,t,w,o)
    return best
def chsh(n,p): # Pauli error w.p. p, uniform X,Y,Z: E -> E(1-4p/3)
    v=1-4*p/3; w=.5+v*math.sqrt(2)/4; return n*kl(w,.75)
for p in (0,.001,.01,.02):
    for n in (30,60,90,150): print(p,n,[round(x,4) if x<1e4 and x>1e-3 else x for x in cliff(n,p)],round(chsh(n,p),2))
