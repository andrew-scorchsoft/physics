"""P78. Python 3 with mpmath. Distances are integer hundredths of a period."""
from collections import Counter
from itertools import product
from functools import lru_cache
import mpmath as mp


def combs():
    left, right = [], []
    for j in range(64):
        y = 100*j
        left.append(((-200, 200), (y+9, y+41), (-50, 8000)))
        right.append(((-200, 200), (y+59, y+91), (0, 8050)))
    left.append(((-200, 200), (0, 6400), (-82, -50)))
    right.append(((-200, 200), (0, 6400), (8050, 8082)))
    return left, right


def corners(boxes):
    c = Counter()
    for box in boxes:
        for i, j, k in product(range(2), repeat=3):
            c[box[0][i], box[1][j], box[2][k]] += (-1)**(i+j+k)
    return c


def pairs(a,b):
    c = Counter()
    for (x,y,z), s in a.items():
        for (X,Y,Z), t in b.items():
            c[abs(x-X),abs(y-Y),abs(z-Z)] += s*t
    return {k:v for k,v in c.items() if v}


def volume(boxes):
    return sum((x[1]-x[0])*(y[1]-y[0])*(z[1]-z[0]) for x,y,z in boxes)


def primitive(x,y,z):
    """Even Newell f. The longitudinal coordinate is first."""
    r = mp.sqrt(x*x+y*y+z*z)
    ans = (2*x*x-y*y-z*z)*r/6
    for a,b in ((y,z),(z,y)):
        m = a*(b*b-x*x)
        if m:
            ans += m*mp.asinh(a/mp.sqrt(x*x+b*b))/2
    if x*y*z:
        ans -= x*y*z*mp.atan(y*z/(x*r))
    return ans


def evaluate(dps, cs, vol):
    with mp.workdps(dps):
        f = lru_cache(None)(primitive)
        def comp(c,i):
            def term(p):
                return f(p[i],p[(i+1)%3],p[(i+2)%3])
            return mp.fsum(s*term(p) for p,s in c.items())/(4*mp.pi*vol)
        # A and B map into each other under (y,z) -> (64-y,80-z).
        u,b = [[comp(c,i) for i in range(3)] for c in cs]
        print('precision',dps)
        show = lambda *xs: print(*(mp.nstr(x,18) for x in xs))
        print('u: x y z'); show(*u)
        print('b: x y z'); show(*b)
        print('trace residuals'); show(sum(u)-1,sum(b))
        tol = mp.mpf('1e-6')
        assert abs(sum(u)-1)<tol and abs(sum(b))<tol
        if not b[1] < -b[0] < 0:
            raise AssertionError('P78 FAIL: required angle not available')
        theta = mp.asin(mp.sqrt(2*b[0]/(b[0]-b[1])))
        rot = lambda v: v[0]*mp.cos(theta)**2+v[1]*mp.sin(theta)**2
        d = mp.degrees(theta)
        ut,bt = rot(u),rot(b)
        mx = mp.sqrt(2)*abs(b[0])-u[0]
        mt = mp.sqrt(2)*abs(bt)-ut
        print('theta (degrees), u(theta), b(theta), stiffness mismatch')
        show(d,ut,bt,abs(bt+b[0]))
        print('margins: x, theta'); show(mx,mt)
        tests = dict(bx=mp.mpf('0.20')<b[0]<mp.mpf('0.32'),
                     by=b[1]<-b[0], angle=65<d<90,
                     match=abs(bt+b[0])<tol, mx=mx>mp.mpf('0.03'),
                     mt=mt<mp.mpf('-0.10'))
        print(tests)
        return u+b+[d,ut,bt,mx,mt], all(tests.values())


if __name__ == '__main__':
    a,b = combs()
    assert volume(a)==volume(b)
    c,d = corners(a),corners(b)
    cs = pairs(c,c),pairs(c,d)
    assert cs[0]==pairs(d,d)
    print('volume per body (periods cubed)',volume(a)/1e6)
    print('distinct weighted differences',*(len(x) for x in cs))
    first,p = evaluate(28,cs,volume(a))
    second,q = evaluate(55,cs,volume(a))
    with mp.workdps(55):
        err = max(abs(x-y) for x,y in zip(first,second))
        print('max absolute precision discrepancy',mp.nstr(err,6))
        assert err<mp.mpf('1e-6') and p and q, 'P78 FAIL'
    print('P78 PASS')
