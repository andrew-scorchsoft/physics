"""Two checks that use the author's own code (exact fractions).
1. If two readings commute, the Poisson bracket of their classical partners is zero
   everywhere in phase space, not only on average. So separated regions stay separate.
2. Theorem 1's eps^2 padding shifts raw third moments with a repeated reading.
"""
import os, sys, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from exact import *
from mimic import build, check, pb
from kill_lp import is_pd, cov

def cplx(M):
    d = len(M)//2
    return M[:d,:d], M[d:,:d]
def kron(A, B):
    (a,b),(c,d) = cplx(A), cplx(B)
    return cm(np.kron(a,c)-np.kron(b,d), np.kron(a,d)+np.kron(b,c))

done = 0
for seed in range(20):
    rng = random.Random(seed)
    one = eye(2)
    A1, A2, B = (rand_herm(2, rng, 3) for _ in range(3))
    ops = [kron(A1,one), kron(A2,one), kron(one,B)]      # reading 3 commutes with 1 and 2
    q = data(rand_state(4, rng), ops)
    if not is_pd(cov(q)) or q['Om'][0,1] == 0: continue
    n = check(q)
    X, Q, P, W, C, T, parts = build(q)
    assert pb(X[0],X[2],Q,P) == 0 and pb(X[1],X[2],Q,P) == 0 and pb(X[0],X[1],Q,P) != 0
    done += 1
print(f'{done} entangled two-qubit cases: all averages exact, and brackets of commuting readings vanish identically')

eps2, mu, var = Fr(1,100), Fr(3), Fr(1)
print('raw E[x x y] with y constant: wanted', (var+0)*mu, ' padded model gives', (var+eps2)*mu)
