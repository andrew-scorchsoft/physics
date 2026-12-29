"""Rational-rank theorem. Method A: null space for additive A in the bicommutant of H, built from
operators on qubits. Method B: rank of the integer relation lattice (exact, incommensurate gaps kept
as integer vectors). Also block conversion and the Pexider ladder."""
import numpy as np, itertools
from fractions import Fraction
s2=2**.5
def solve(gaps):
    """gaps: list of integer vectors (coefficients of 1, sqrt2). Two-level copies. Unknown: response a_i of each.
    Method A: sum a_i n_i must be constant on every shell of total energy (float energies)."""
    n=len(gaps); w=np.array([g[0]+g[1]*s2 for g in gaps]); states=np.array(list(itertools.product((0,1),repeat=n)))
    e=states@w; rows=[]
    for i in range(len(states)):
        for j in range(i): 
            if abs(e[i]-e[j])<1e-9: rows.append(states[i]-states[j])
    r=np.linalg.matrix_rank(np.array(rows)) if rows else 0
    return n-r
def rat(gaps): return np.linalg.matrix_rank(np.array(gaps))
for name,g in {"two equal":[(1,0)]*2,"1,1,2":[(1,0),(1,0),(2,0)],"1,2 (too few copies)":[(1,0),(2,0)],
  "2,2,2,3,3":[(2,0)]*3+[(3,0)]*2,"1,1,r2,r2":[(1,0)]*2+[(0,1)]*2,"1,1,r2,r2,1+r2":[(1,0)]*2+[(0,1)]*2+[(1,1)]}.items():
    print(f"{name:25s} free couplings by null space {solve(g)}   rational rank {rat(g)}")
print("operator check, gaps 1,1,sqrt2,sqrt2 with a=(.7,.7,-.4,-.4): random energy-preserving unitary")
rng=np.random.default_rng(1); w=np.array([1,1,s2,s2]); st=np.array(list(itertools.product((0,1),repeat=4))); e=np.round(st@w,9)
U=np.zeros((16,16),complex)
for v in np.unique(e):
    ix=np.where(e==v)[0]; q,_=np.linalg.qr(rng.normal(size=(len(ix),)*2)+1j*rng.normal(size=(len(ix),)*2)); U[np.ix_(ix,ix)]=q
for a in ([.7,.7,-.4,-.4],[.7,.6,-.4,-.4]):
    A=np.diag(st@np.array(a)); print("  a=",a,"||[U,A]|| =",round(np.linalg.norm(U@A-A@U,2),6))
print("Pexider ladder: a1(n)+a2(m)=f(n+m), solution dimension (3 = two constants and one slope)")
for d1,d2 in ((2,2),(2,5),(4,4)):
    nf=d1+d2-1; M=[]
    for n in range(d1):
        for m in range(d2):
            r=np.zeros(d1+d2+nf); r[n]=1; r[d1+m]=1; r[d1+d2+n+m]=-1; M.append(r)
    print("  ",d1,d2,"dim",d1+d2+nf-np.linalg.matrix_rank(np.array(M)))
print("Block bound: worst mismatch allowed |a1/w1-a2/w2| <= (K+|a2|/2)/(N w1); test by scan")
w1,w2,K=1.,s2,0.3; a2=1.0
for N in (1,10,100,1000):
    # largest a1 for which every block n<=N obeys |n a1 - round(n w1/w2) a2|<=K
    n=np.arange(1,N+1); M=np.round(n*w1/w2); hi=((K+M*a2)/n).min(); lo=((M*a2-K)/n).max()
    dev=max(abs(hi-w1*a2/w2),abs(lo-w1*a2/w2)) if hi>=lo else float('nan')
    print(f"   N={N:5d} actual max deviation {dev:.5f}  bound {(K+.5*a2)/(N*w1):.5f}  feasible {hi>=lo}")
K=.6
for N in (1,10,100,1000):
    n=np.arange(1,N+1); M=np.round(n*w1/w2); hi=((K+M*a2)/n).min(); lo=((M*a2-K)/n).max()
    print(f"   K=.6 N={N:5d} actual {max(abs(hi-1/s2),abs(lo-1/s2)):.5f} bound {(K+.5)/N:.5f} feasible {hi>=lo}")
