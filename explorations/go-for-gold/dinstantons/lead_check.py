"""Independent check of the connected k-instanton number, by the arm-leg formula for U(1) N=2* theory
on C^2 (neither earlier agent used it), plus the k = 2 curvature integral. Exact arithmetic. Seconds."""
from sympy import Rational as Q, symbols, integrate, pi, oo, divisors
from sympy.utilities.iterables import partitions
import random
def parts(k):
    for p in partitions(k):
        yield sorted([a for a, n in p.items() for _ in range(n)], reverse=True)
def Z(k, e1, e2, m):
    tot = Q(0)
    for Y in parts(k):
        YT = [sum(1 for r in Y if r > j) for j in range(Y[0])]
        w = Q(1)
        for i, r in enumerate(Y):
            for j in range(r):
                E = -(YT[j]-i-1)*e1 + (r-j-1+1)*e2          # -leg*e1 + (arm+1)*e2
                w *= (E-m)*(e1+e2-E-m)/(E*(e1+e2-E))
        tot += w
    return tot
def log_series(z):                                           # z[0] = 1
    L = [Q(0)]*len(z)
    for n in range(1, len(z)):
        L[n] = z[n] - sum(Q(j, n)*L[j]*z[n-j] for j in range(1, n))
    return L
random.seed(1); K = 8
for trial in range(4):
    e1, e2, m = [Q(random.randint(1, 60), random.randint(61, 97)) for _ in range(3)]
    if trial == 3: m = Q(0)
    z = [Q(1)] + [Z(k, e1, e2, m) for k in range(1, K+1)]
    L = log_series(z)
    r = [L[k]/L[1] for k in range(1, K+1)]
    want = [sum(Q(1, d) for d in divisors(k)) for k in range(1, K+1)]
    print('e1,e2,m =', e1, e2, m, '| full Z_k:', [round(float(x), 3) for x in z[1:5]], '| connected/Z_1:', r, 'OK' if r == want else 'FAIL')
# full Z_2 depends on direction of the limit
e = Q(1); print('Z_2 at m=0:', Z(2, e, 2*e, Q(0)), ' at m=e1:', [Z(2, e, 2*e, e), 'Z_1=0 there'], ' at m=10e:', Z(2, e, 2*e, 10*e))
a, r = symbols('a r', positive=True)                         # Eguchi-Hanson: Riem^2 = 384 a^8/r^12, volume pi^2 r^3 dr
print('k=2 bulk Euler integral:', integrate(384*a**8/r**12*pi**2*r**3, (r, a, oo))/(32*pi**2))
print('k-powers: 4 bosons 1/2 each, 8 fermions -1/2 each, U(1) volume -1/2 ->', Q(4, 2)-Q(8, 2)-Q(1, 2))
