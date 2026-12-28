"""D167. Rational checks of the bounds in TWO167, BOUND167 and NOISE167."""
from fractions import Fraction as F
from math import factorial


def lower_exp(n):
    return sum(F(n**j, factorial(j)) for j in range(150))


def upper_tail(mu, k):
    return F(mu**k, factorial(k)) / lower_exp(mu) / (1 - F(mu, k+1))


def geometry():
    # Enclose H and l by squaring. Positive A*, B* and s*.
    k = F('0.1')
    H, J = F('2.0056171'), F('2.0056172')
    l, L = F('.9949874'), F('.9949875')
    assert H**2 < 4 + F('2.25')*k*k < J**2
    assert l*l < 1-k*k < L*L
    a, A = F('.625')/J, F('.625')/H
    b, B = 4*l/J, 4*L/H
    s, S = a*F('.6'), A*F('.6')
    R, r = F('2.5'), F('1.5')
    assert F('.67') < (a+r)/(R+S) < (A+r)/(R+s) < F('.68')
    assert F('.51') < (r-A)/(R-s) < (r-a)/(R-S) < F('.52')
    assert F('.73') < b/(R+S) < B/(R+s) < F('.74')
    assert F('.85') < b/(R-s) < B/(R-S) < F('.86')
    assert F('1.5') < (b/(R+S)+b/(R-s))/L
    assert (B/(R+s)+B/(R-S))/l < F('1.61')
    assert F('.17') < s-F('.0026') < S+F('.0026') < F('.20')
    assert 0 < l*a-k*(B+F('.5')) < L*A-k*(b+F('.5')) < F('.095')
    assert F('.17')*F('.96')**37*(1-F('.9711')**13)*F('.22') > F('.0025')
    # 3.14 < pi < 22/7
    assert F(22, 7)*F('3.22e-6')**2/24 < F('1.5e-12')
    delta = F('4.999998')**2-F('3.000002')**2-F('1e-12')-F('.004')**2
    assert F('33.4') < F('3.14')*delta**2/24
    assert F(22, 7)*256/24 < F('33.6')
    assert (F('33.4')-200*F('2e-7')-F('6e-12'))*F('.998') > 33
    assert (F(1, 38)-F(1, 51))*480*(F(16, 3)+F(37, 12)) < 28
    assert lower_exp(24)*F('5e-11') > 1 and 3**(24**2) < 10**300
    assert F(11, 4)**14*F('7e-7') < 1 and F(2718, 1000)**196 > 10**85


def insertion():
    m = F('7e-12')
    b0, b1 = F(80000, 79403), F(-893010, 79403)
    assert abs(b0*(b1+b0**2)) < 11 and 11+110*(1+b0) < 240
    assert b0**4 < 2
    # From the second term onwards the successive ratio is at most 2*3136*m/3.
    legs = (240**2+2)*133*m + (3200**2*3136**2+2)*136*m*m/2/(1-2*3136*m/3)
    p = sum(F(33**j, factorial(j)) for j in range(6))/lower_exp(33)
    direct = 160*(2*b0**2*110*p+110**2*p**2)
    assert p < F('2e-9') and direct < F('.00008') and legs < F('.00006')
    assert upper_tail(4, 201) < F('1e-100')
    assert 8*upper_tail(34, 160) < F('1e-45')
    assert 204**2*55*56**164 < 10**294
    assert b0**4*(2*F('1e-11')*15 + 15*F('1e-19')) < F('1e-8')
    net = b0**4 * F('.0025')/F('1.002') - legs - direct - F('1e-8')
    assert net > F('.002')
    assert net*F('.998')*F('.6')**2 > F('.0001')
    assert 3200**2/(1-3135*m) < 2*10**7
    assert 10**24*2400*F('1.002')*2*10**7 < 10**40
    print('Upper errors for legs and direct counts', float(legs), float(direct))
    print('Lower bound on normalised integrand', float(net))
    print('Clipped covariance derivative > 1e-5004 a. Noisy TV < 1e-980.')


if __name__ == '__main__':
    geometry()
    insertion()
