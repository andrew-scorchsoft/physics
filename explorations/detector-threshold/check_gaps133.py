"""Two checks of the spacing statistic in G21. No simulated wave data."""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt

def gap_bounds(js, scale=10**12):
    m = [isqrt(j*scale**2) for j in js]
    for j, k in zip(js, m):
        assert k*k <= j*scale**2 < (k+1)**2
    # In the symmetric six-point list, counted once per unordered pair,
    # the positive offsets have weights 1,3,5 and negatives opposite.
    lower = sum((2*i+1)*k for i, k in enumerate(m))
    return Q(lower,scale), Q(lower+9,scale)

def test():
    a,b=(1,5,6),(2,3,7)
    for p in range(3):
        assert sum(j**p for j in a)==sum(j**p for j in b)
    lo,hi=gap_bounds(a)
    low,high=gap_bounds(b)
    assert Q(116530105,10**9)<lo-high<hi-low<Q(116530107,10**9)
    print("Spacing difference between",float(lo-high),"and",float(hi-low))
    # On a rational proxy test the derivative of the unsplit two-label
    # bridge against arbitrary identical local weights. Equal sums of
    # offsets and their squares cancel all separable polynomial pieces.
    stats=[]
    for js in (a,b):
        ds=sorted(s*isqrt(j*10**24)*Q(1,2*10**12) for j in js for s in (-1,1))
        gaps=sum(y-x for x,y in combinations(ds,2))
        weights=[(Q(-1,50),3),(Q(0),-4),(Q(1,100),2)]
        times=[(Q(1,2)+(d+t)/5,w) for d in ds for t,w in weights]
        raw=sum(w*v*(min(x,y)-x*y) for x,w in times for y,v in times)/2
        stats.append((raw,gaps))
    assert stats[0][0]-stats[1][0]==-(stats[0][1]-stats[1][1])/10
    print("Direct unsplit bridge check passed")

if __name__=="__main__":
    test()
