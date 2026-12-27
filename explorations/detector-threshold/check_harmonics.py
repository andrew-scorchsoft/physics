"""Angular variance bounds at T = 1, L = 2. See HARMONICS.md."""
from collections import defaultdict
from functools import cache
from math import comb, factorial, prod

from flint import arb, ctx, fmpz

ctx.prec = 224
pi = arb.pi()
kappa = 170737*arb(6).sqrt()/(8*79403)
layers = (80000, -893010, 2729690, -4341160, 3760800, -1336320)


def edge(n):
    return arb(sum(b*comb(n, j)*3**(n-j) for j, b in enumerate(layers)
                   if j <= n))/(79403*4**(n+1))


def conditional(M):
    """Upper bounds for E[G_n²] in a uniform diamond by exact count."""
    w = [fmpz(factorial(2*j)*factorial(2*j+1)) for j in range(M+1)]
    # prob[a,b,c] ∝ E[X^a Y^b (1-X-Y)^c], denominator w[M].
    rem = [[12*w[a]*w[b]*(w[M]//w[1+a+b])
            for b in range(M-a)] for a in range(M)]
    u = list(map(edge, range(M+1)))
    mean, second = [u[0]], [u[0]**2]
    # Accumulate contributions to the first and second moment separately.
    rows = [[arb(0)]*n for n in range(M+1)]
    squares = [[arb(0)]*n for n in range(M+1)]
    binoms = [[fmpz(comb(n, k)) for k in range(n+1)] for n in range(M+1)]
    for c in range(M):
        for a, row in enumerate(rem):
            for b, mass in enumerate(row):
                n = a+b+c+1
                t = mass*binoms[n-1][a]*binoms[b+c][b]
                rows[n][a] += t*u[b]
                squares[n][a] += t*u[b]**2
        rem = [[x-y-z for x, y, z in zip(row, row[1:], nxt)]
               for row, nxt in zip(rem, rem[1:])]
    for n in range(1, M+1):
        m = u[n] + n*sum(x*y for x, y in zip(mean, rows[n]))/w[M]
        mean.append(m)
        second.append(2*u[n]*m-u[n]**2 +
                      n*n*sum(x*y for x, y in zip(second, squares[n]))/w[M])
    return second


def differentiate(poly):
    # z d_y - y d_z on f times a polynomial in y,z,d^-1,u=-log d.
    ans = defaultdict(int)
    for (y, z, i, l), coeff in poly.items():
        if y:
            ans[y-1,z+1,i,l] += y*coeff
        if z:
            ans[y+1,z-1,i,l] -= z*coeff
        for t, c in [(1, -2), (3, 16)]:
            ans[y+1,z+t,i+1,l+1] += 2*c*coeff
            ans[y+1,z+t,i+1,l] -= i*c*coeff
            if l:
                ans[y+1,z+t,i+1,l-1] -= l*c*coeff
    return {key: value for key, value in ans.items() if value}


def angular_squares(K):
    p = {(0, 0, 0, 0): 1}
    for m in range(K+1):
        square = defaultdict(int)
        for (a,b,i,l), x in p.items():
            for (u,v,j,r), y in p.items():
                assert (a+u)%2 == (b+v)%2 == 0
                square[(a+u)//2,(b+v)//2,i+j,l+r] += x*y
        yield square
        p = differentiate(p)


def quadrature(K):
    sums = defaultdict(arb)
    order = 256
    for j in range(order):
        x, w = arb.legendre_p_root(order,j,weight=True)
        for panel in range(4):
            v = (x+1+2*panel)/4
            u = arb(4).log()+v**4
            d = (-u).exp()
            t = (arb(1)/4-d).root(4)
            powers = [u**l for l in range(2*K+1)]
            weight = w*v**3*(-2*u*u).exp()*d**16
            for i in range(-15,2*K+1):
                for l in range(2*K+1):
                    term = weight*powers[l]*t**3
                    sums[0,i,l] += term
                    sums[1,i,l] += term*t*t
                weight /= d

    @cache
    def integral(h, i, l):
        power, odd = divmod(h, 2)
        assert all((odd, i-j, l) in sums for j in range(power+1))
        return sum(comb(power, j)*(-1)**j*(arb(1)/4)**(power-j)
                   * (sums[odd,i-j,l] + arb(0,'1e-42')) for j in range(power+1))

    return integral


def moments(K):
    integral = quadrature(K)
    angular = list(angular_squares(K))

    @cache
    def beta(y, z):
        return (arb(2)**(-z-1.5)*arb(y+.5).gamma()*arb(z/2+.25).gamma())

    @cache
    def core(m, n):
        groups = defaultdict(arb)
        for (y,z,i,l), coeff in angular[m].items():
            h = 2*(n+y)+z
            groups[h,i,l] += coeff*beta(y,z)
        return sum(c*integral(h,i,l)/arb(1.75+h/2).gamma()
                   for (h,i,l), c in groups.items())/4**m

    @cache
    def end(m, j, k):
        return (2**(j+k)*arb(j+.5).gamma()*arb(k+.5).gamma()
                *core(m,j+k))

    @cache
    def both(m, j, k):
        return sum(comb(2*m,2*r)*comb(2*j,2*s)*comb(2*k,2*t)
                   *end(r,s,t)*end(m-r,j-s,k-t)
                   for r in range(m+1) for s in range(j+1) for t in range(k+1))

    @cache
    def weighted(m, j):
        return ((pi/6)**j * sum(comb(2*j,2*k)*8**(2*j-2*k)*both(m,j,k)
                                for k in range(j+1))/2)
    return weighted


def angular_majorant(N, roots):
    p = [1]
    for j in roots:
        p = [x-j*j*y for x,y in zip([0]+p,p+[0])]
    norm = prod(N*N-j*j for j in roots)
    return [arb(c)/norm for c in p]


def variance_lower():
    n = 128
    s = arb(1)/16
    assert 8*pi/24*arb(.25).gamma()*arb(2.5).gamma()/arb(2.75).gamma() < arb('3.14')
    # X=(t-x)/sqrt(2), s=Y²+y²+4z⁴, X in [-1/4,1/4].
    root = arb(2).sqrt()
    volumes = [8*pi/(5*root)*(s*i/n)**1.25 for i in range(n+1)]
    masses = [sum((volumes[i]-volumes[i-1])
                  *(-2*(arb(1)/4-(arb(k+1)/n)**2-s*i/n).log()**2).exp()
                  for i in range(1,n+1))/n for k in range(n//4)]
    masses = masses[::-1]+masses
    section = [8*pi/(5*root)*(arb(1)/4-(arb(i)/n)**2)**1.25/n
               for i in range(1,n//2+1)]
    saved = [(4*sum(section[max(0,j+1):])).exp()
             for j in range(-n//4,n//4)]
    masses = [x*z for x,z in zip(masses,saved)]
    v = arb(0)
    for j in range(1, len(masses)):
        low = (8-root/2)*root*(j-1)/n-arb(1)/2
        if low <= 0:
            continue
        high = (8+root/2)*root*(j+1)/n
        a, b = pi/6*low**2, pi/6*high**2
        # fraction of the diamond outside both windows
        c = 1-6*((1+root/4)/(8-root/2))**2
        def weight(a):
            return (-a).exp()*c*a/(1+c*a)
        a2 = pi/6*(low+arb(1)/4)**2
        factor = (weight(a).min(weight(b))+weight(a2).min(weight(b)))/2
        v += factor*sum(x*y for x,y in zip(masses[::-1],masses[j:]))
    return v*kappa**2*arb('-3.14').exp()*(edge(0)-edge(1)-edge(0)**2)**2


def count_check():
    assert pi**2*(arb(1)/32-arb(4)/(3*8**3)+arb(9)/512)*4 < arb('1.83')
    assert all(abs(edge(n)) < arb('.515') for n in range(160))
    assert 14*arb(.75)**160*sum(comb(160, j)/arb(3)**j for j in range(6)) < arb('.515')
    for n, val in enumerate(conditional(159)):
        assert (arb('2.83')+arb(n)/2)**2*val < (
            arb('.52')+arb('.44')*n+arb('.063')*comb(n,3)*6
            +arb('.00029')*comb(n,4)*24+arb('.0000084')*comb(n,6)*720
            +arb('1.31')*(n==1)), n
    assert 2*arb(-70).exp()*arb(70)**160/factorial(160)*arb(83)**2*(
        8*arb(160).root(4)).exp() < arb('.001')
    assert arb('.521')+arb('1.31')/arb(1).exp() < arb('1.01')


def fft_check(weighted):
    """Independent numerical comparison, not part of the bounds."""
    import numpy as np

    h, b = np.polynomial.legendre.leggauss(80)
    v = np.sin(np.arange(256)*np.pi/256)**2
    area = np.zeros(129)
    for x, bx in zip((h+1)/8, b/8):
        y = 5*(h[:, None]+1)/32
        d = .25-x-y*(1-v)-4*y*y*v*v
        f = np.exp(-np.log(np.maximum(1e-100, d))**2)
        spectrum = np.fft.rfft(f, axis=-1)/len(v)
        area += np.pi**2*bx*(b*5/32) @ (abs(spectrum)**2)
    # Split the unresolved Nyquist bin evenly between its signs.
    area[-1] /= 2
    full = np.r_[area[1:][::-1], area]
    power = np.convolve(full, full)
    for m in range(7):
        value = power @ (np.arange(-256,257, dtype=float)**(2*m))
        error = value/float(2*weighted(m,0))-1
        print('FFT', m, 'relative difference', error)
        assert abs(error) < 1e-6


if __name__ == '__main__':
    import sys
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    count_check()
    lower = variance_lower()
    assert lower > arb('6.18e-11')
    print('variance lower', lower)
    weighted = moments(6)
    print('A', (2*weighted(0,0)).sqrt())
    for N, roots, bound in [(2,[0,1,3,4],'6.45e-10'), (4,[0,1,2,3,6,7],'4.04e-12'),
                            (8,list(range(6)),'1.22e-15'), (16,list(range(6)),'1.35e-19')]:
        p = angular_majorant(N,roots)
        a = [sum(x*weighted(m,j) for m,x in enumerate(p)) for j in range(7)]
        ans = kappa**2*sum(arb(c)*a[j] for j,c in
                           [(0,'1.01'),(1,'.44'),(3,'.063'),(4,'.00029'),(6,'.0000084')])
        assert ans < arb(bound)
        print(N, 'to', 4 if N == 2 else 'continuous', ans)
    if '--check' in sys.argv:
        fft_check(weighted)
