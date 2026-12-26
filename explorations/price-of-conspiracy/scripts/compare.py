"""Numbers used in the paper: Bankston's game and the single-run targets of Araujo, Hirsch and Quintino."""
import math, functools
from clifford import eps_bound
simple = lambda N: min(1, math.sqrt(15)*2**(-N/2)*(2**N+1)/(2**N-1))
eps = functools.lru_cache(None)(lambda N: eps_bound(N) if N <= 60 else simple(N))   # the closed form is weaker, so still proved
om = lambda n, m: 2.**-m+(1-2.**-m)*eps(n-m+1)
print("Pairs for classical chance <= 1e-5, no noise:", next(n for n in range(4, 200) if min(om(n, m) for m in range(1, n)) <= 1e-5))
def noisy(p, target=1e-5, win=.99):
    for n in range(4, 600):
        t = next(t for t in range(n) if sum(math.comb(n, i)*p**i*(1-p)**(n-i) for i in range(t+1)) >= win)
        K = sum(math.comb(n, i)*3**i for i in range(t+1))
        if K*min(om(n, m) for m in range(1, n)) <= target: return n, t
for p in (.001, .01, .02): print(f"Same with Pauli error {p} per pair, winning at least 99% of the time (n, t):", noisy(p))
pr = math.prod(1/(1+2.**-i) for i in range(1, 200)); print("Chance that the overlap is exactly M is at least", round(pr, 5), "inverse", round(1/pr, 4))
# exact constant: Val(Z_{n/2}) <= (1/pr) * omega(n, n/2) <= C * 2^(-n/4)
print("largest (1/pr)*omega(n,n/2)*2^(n/4), n even up to 400:", round(max((2.**-(n//2)+(1-2.**-(n//2))*simple(n//2+1))/pr*2**(n/4) for n in range(2, 401, 2)), 3))
print("same, eps not capped at 1, n >= 8:", round(max((2.**-(n//2)+simple(n//2+1))/pr*2**(n/4) for n in range(8, 401, 2)), 3))
print("113 magic squares:", (math.sqrt(66)/9)**113)
