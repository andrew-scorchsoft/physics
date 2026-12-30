"""Integer upper sums for the mirror poses in CAP177.md. No third-party packages."""
from math import factorial, isqrt, comb

F = factorial(13)
BETA = {(i, j): F * factorial(i) * factorial(j) // factorial(i + j + 1)
        for i in range(7) for j in range(7)}
# Coordinates have denominator G. The x,y cells have side h/G.
G, h = 10**8, 5*10**5
L, C = 99498743, 250311082
assert L**2 < 99 * G**2 // 100 < (L+1)**2
assert (2*C - L)**2 <= 4*(4*G**2 + 225*G**2//10000)
assert (2*(C+2) - L - 1)**2 >= 4*(4*G**2 + 225*G**2//10000)


def support(x, y, sign):
    """Lower bounds on planar distance and direction cosines across one cell."""
    a = max(0, 3*G//2 + min(sign*(u//10 + v*l//G)
                            for u in (x, x+h+2) for v in (y,y+h)
                            for l in (L,L+1)) - 2)
    b = max(0, x*L//G - (y+h)//10 - G//2)
    r = isqrt(a*a+b*b)
    return r, min(a,b), max(a,b)


def cap(r, small, large, gap):
    """Bound cap by (p/q) * (scaled time slack)^degree."""
    t = r+1
    if 3*G*small >= gap*t and small:
        return 3, t*t, 6*small*large*G**3
    if 2*G*large >= gap*t and large:
        return 2, t, 2*large*G**2
    return 1, 1, G


def cell(x, y):
    panes = [support(u, y, s) for s in (1,-1) for u in x]
    rp = max(panes[0][0], panes[1][0])
    rm = max(panes[2][0], panes[3][0])
    w = 5*G - rp - rm
    if w <= 0:
        return 0
    num, den = 1, F*G
    powers = []
    for i, (r, small, large) in enumerate(panes):
        delta = (rp if i < 2 else rm) - r
        n,p,q = cap(r, small, large, w+delta)
        num *= p
        den *= q
        powers.append([(j,comb(n,j)*delta**(n-j)) for j in range(n+1) if delta or j == n])
    # For each sign, choose a cap with zero delta and the highest degree.
    m, n = [max(poly[-1][0] for poly in row if len(poly) == 1)
            for row in (powers[:2], powers[2:])]
    # sqrt(40*w/G)/(sqrt(m+1)+sqrt(n+1)), rounded up
    z = 1 + isqrt(40*w*G**3//(isqrt((m+1)*G**2)+isqrt((n+1)*G**2))**2)
    num *= z
    den *= G
    val = 0
    for i,a in powers[0]:
        for j,b in powers[1]:
            for k,c in powers[2]:
                for l,d in powers[3]:
                    val += a*b*c*d * w**(i+j+k+l+1) * BETA[i+j,k+l]
    return (num*val*10**35 + den-1)//den


def upper(d):
    assert d % (2*h) == 0
    total = 0
    for x in range(0,d//2,h):
        xs = C-d//2+x, C-d//2-x-h
        total += sum(cell(xs,y) for y in range(-4*G,4*G,h))
    # Half x strip, z integrated, mixed difference <= 2, intensity <= 1.002
    return total * 2 * 2 * 1002 * h**2, 1000 * G**2 * 10**35


if __name__ == '__main__':
    # Bounds expressed in units of 10^-14. Only the display uses floats.
    for d, limit in [(50,131), (70,16200), (75,43200), (80,109000),
                     (90,579000), (100,2590000), (104,4530000)]:
        a,b = upper(d*G//100)
        assert a * 10**14 < b * limit
        print(d/100, a/b)
