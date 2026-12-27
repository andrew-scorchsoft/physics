"""Total labelled sum over all strict three-layer shapes, full action, and the largest single shape (log2)."""
from three_total import strict
from math import factorial,log2
for n in (6,8,10):
    for be in (0.36,0.41,0.46,0.5):
        v=[(factorial(n)/factorial(a)/factorial(b)/factorial(n-a-b)*strict(a,b,n-a-b,be)) for a in range(1,n-1) for b in range(1,n-a)]
        print("n=%d beta/pi %.2f total %.1f largest shape %.1f  log2 n! %.1f"%(n,be,log2(abs(sum(v))),log2(max(map(abs,v))),log2(factorial(n))),flush=True)
