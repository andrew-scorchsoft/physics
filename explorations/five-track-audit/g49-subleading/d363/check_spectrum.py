"""Mixed spectrum and shear tests. Only the last test uses a smooth trial seed."""
from collections import defaultdict
from functools import cache
from math import factorial, gcd, pi, ceil, sqrt
import cmath
import itertools
import numpy as np
from scipy.integrate import quad
from scipy.special import erfcx
from sympy import divisors, mobius


@cache
def div(n):
    return tuple(map(int, divisors(n)))


@cache
def sigma(n):
    return sum(d**3 for d in div(n))


@cache
def mu(n):
    return int(mobius(n))


# Explicit Fock construction with repeated creation operators and Pauli exclusion.
Nmax = 20
def fock(signed):
    data = [defaultdict(int) for n in range(Nmax+1)]
    data[0][0] = 1
    spin = [2, -2]+[0]*6
    chir = [1, -1]*4
    for _ in range(2):
        f = defaultdict(int)
        for j, number in data[0].items():
            for m in spin+chir:
                f[m+j] += number*(-1 if signed and m % 2 else 1)
        data[0] = f
    for n in range(1, Nmax+1):
        for m in spin+chir:
            # Ascend in level for bosons and descend for fermions.
            levels = range(n, Nmax+1) if m % 2 == 0 else range(Nmax, n-1, -1)
            for lev in levels:
                for j, number in data[lev-n].items():
                    data[lev][j+m] += number*(-1 if signed and m % 2 else 1)
    return data


signed = fock(True)
absolute = fock(False)
D = [sum(b.values()) for b in absolute]
assert D[:5] == [256, 4096, 36864, 245760, 1347584]
for n in range(Nmax+1):
    assert all(num == signed[n][j]*(-1 if j % 2 else 1)
               for j, num in absolute[n].items())
    first = 12 if n else 8
    for k in range(first):
        assert sum(j**k*num for j, num in signed[n].items()) == 0
    moment = sum(j**first*num for j, num in signed[n].items())
    assert moment == factorial(first)*(sigma(n) if n else 1)
    # Alternative count from the ordinary product's logarithmic derivative.
    assert n*D[n] == sum(16*D[n-i]*sum(i//l for l in div(i) if l % 2)
                         for i in range(1, n+1))
print("Explicit graded/ungraded one-string Fock counts and first moments to N=20")


def c1(r, w):
    return r**3*sum((w//h)**3 for h in div(w) if gcd(h, r) == 1)


def ck(r, w, k):
    return sum(e*c1(r//e, w) for e in div(gcd(r, k)))


for r, w, k in itertools.product(range(1, 29), range(1, 21), [1, 2, 3, 4, 6, 12]):
    direct = sum(cmath.exp(-2j*pi*k*a/r)*sigma(w*gcd(a, r)) for a in range(r))
    assert abs(direct-ck(r, w, k)) < 3e-13*(r*w)**3
    assert c1(r, w) == sum(mu(l)*sigma(w*r//l) for l in div(r)) >= (r*w)**3
    # Coefficient-wise double Dirichlet-series check via inclusion-exclusion.
    assert ck(r, w, k) == sum(e*mu(m)*m**3*(r//(e*m))**3*sigma(w//m)
                               for e in div(gcd(r, k)) for m in div(gcd(r//e, w)))
    if w*r <= Nmax:
        assert sum(mu(l)*D[w*r//l] for l in div(r)) > 0
assert D[2]-D[1] == 32768
print("3360 independent residue sums, Möbius and Dirichlet identities; unsigned sieve positive")

for r in (1, 3, 5):
    for ia in (40, 80, 160):
        scale = r*ia
        mass = sum(c1(r, w)*erfcx(sqrt(pi)*w/scale) for w in range(scale, 2*scale+1))
        assert mass >= r**7*ia**4*erfcx(2*sqrt(pi))
print("Full moving-band lower bound checked at nine cutoffs")


# (5) tested by integrating the original axion-periodic sum, including q=0.
# A compact seed in the inverse tension squared. We select Fourier modes
# 0, +/-1, +/-2, also testing the signs by a nonsymmetric real seed.
coeff = {0: 1, 1: .19j, -1: -.19j, 2: .07, -2: .07}
def e(x):
    return cmath.exp(2j*pi*x)


def seed(tau):
    return max(1-.18/tau.imag, 0)**6 * sum(v*e(n*tau.real) for n,v in coeff.items())


def orbit(tau):
    total = seed(tau)
    for r in range(1, 6):
        for a in range(-12, 13):
            if gcd(a,r) != 1:
                continue
            l = pow(a, -1, r)
            total += seed((l*tau+(1-a*l)//r)/(a-r*tau))
    return total


def integrate(f, a, b):
    return (quad(lambda x: f(x).real, a, b, epsabs=1e-11, epsrel=1e-11, limit=150)[0]
            +1j*quad(lambda x: f(x).imag, a, b, epsabs=1e-11, epsrel=1e-11, limit=150)[0])


for y, k in ((.4, 1), (.4, 2), (.7, 3)):
    main = integrate(lambda x: orbit(x+1j*y)*e(-k*x), 0, 1)
    alt = coeff.get(k, 0)*max(1-.18/y, 0)**6
    for r in range(1, ceil(1/sqrt(.18*y))):
        upper = sqrt(y/(r*r*.18)-y*y)
        for n,c in coeff.items():
            klooster = sum(e((-k*a-n*pow(a,-1,r))/r) for a in range(r) if gcd(a,r)==1)
            def term(z):
                b = r*r*(z*z+y*y)
                return c*e(k*z+n*z/b)*(1-.18*b/y)**6
            alt += klooster*integrate(term, -upper, upper)
    assert abs(main-alt) < 5e-10, (main, alt)
print("Finite-support duality seed: original orbit and Kloosterman projection agree")
