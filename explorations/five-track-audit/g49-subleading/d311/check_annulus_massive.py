"""Check source-only mixed annulus angle expansion and massive Mellin coefficient.
The sign is fixed by the retained light trace; this is not the connected photon amplitude.
"""
import mpmath as m
m.mp.dps=60
pi=m.pi
def theta(k,z,l):return m.jtheta(k,pi*z,m.exp(-pi*l))
def eta(l):
    q=m.exp(-2*pi*l)
    return m.exp(-pi*l/12)*m.qp(q,q)
def char(J,l):
    z=1j*l/2; d=1j*l*J
    return -(theta(1,z,l)*theta(1,d,l))**2/(eta(l)**6*theta(1,z+d,l)*theta(1,z-d,l))
def coeff(l):return 4*pi**4*l**4/3*(theta(2,0,l)**4+theta(3,0,l)**4-1)
for l in map(m.mpf,['0.2','0.5','1','2','4']):
    j=m.mpf('0.000001')
    light=2*m.cosh(2*pi*l*j)-2
    exact=char(j,l)
    v=m.re((exact-light)/j**4);pred=coeff(l)
    assert m.almosteq(m.im(exact),0,abs_eps=m.mpf('1e-50'))
    assert abs(v/pred-1)<m.mpf('1e-7'),(l,v,pred)
    print('l',l,'massive J4 coefficient',m.nstr(pred,14),'ratio',m.nstr(v/pred,12))
# Modular transform for l<1 protects small-l evaluation.
def theta_sum(l):
    if l<1:
        return (theta(4,0,1/l)**4+theta(3,0,1/l)**4)/l**2-1
    return theta(2,0,l)**4+theta(3,0,l)**4-1
massive_mellin=m.quad(lambda x:x**3*theta_sum(x),[0,.25,1,4,15,40]);expected=7*m.zeta(3)/5
assert abs(massive_mellin-expected)<m.mpf('1e-35')
print('Mellin',m.nstr(massive_mellin,30),'expected',m.nstr(expected,30))
print('J^4 coefficient',m.nstr(4*pi**4*massive_mellin/3,25),'scaled t² j⁴',m.nstr(7*m.zeta(3)/(960*pi**2),20))
# Light orientifold-free measure sanity test in h>|J|, using expm1 for small l.
h=m.mpf('.3');J=m.mpf('.07')
I=m.quad(lambda l:m.exp(-2*pi*l*h)*4*m.sinh(pi*l*J)**2/l,[0,1,5,m.inf])
assert abs(I-m.log(h*h/(h*h-J*J)))<m.mpf('1e-50')
Cp=4*pi**4/3*m.quad(lambda l:-2*pi*l**4*theta_sum(l),[0,.25,1,4,15,50]);assert abs(Cp+16*pi**4*m.zeta(5))<m.mpf('1e-35')
print('Light determinant and massive derivative checks passed')
# Source-only higher powers from Weierstrass/theta recurrence.
def E4(l):
    return (theta(2,0,l)**8+theta(3,0,l)**8+theta(4,0,l)**8)/2
def E6(l):
    T2,T3,T4=(theta(k,0,l)**4 for k in [2,3,4]);return (T2+T3)*(T3+T4)*(T4-T2)/2
for l in map(m.mpf,['.3','.8','1.7','3.5']):
    c6=4*pi**6*l**6/45*(E4(l/2)+E4(l)); c8=4*pi**8*l**8/315*(2*E6(l)-E6(l/2))
    # high-precision small-J direct check first subtract lower powers
    J=m.mpf('1e-5');v=(char(J,l)-4*pi**2*l**2*J**2-(coeff(l)+4*pi**4*l**4/3)*J**4-c6*J**6)/J**8
    assert abs(m.re(v)/c8-1)<m.mpf('1e-6')
    print('J8 test',l,m.nstr(m.re(v)/c8,12))
# Modular transformations E4(i l)=l^-4 E4(i/l); E6(i l)=-l^-6 E6(i/l).
def e4stable(l): return E4(l) if l>=1 else E4(1/l)/l**4
def e6stable(l): return E6(l) if l>=1 else -E6(1/l)/l**6
M6=m.quad(lambda l:l**5*(e4stable(l/2)+e4stable(l)-2),[0,.25,1,4,15,50])*4*pi**6/45
M8=m.quad(lambda l:l**7*(2*e6stable(l)-e6stable(l/2)-1),[0,.25,1,4,15,50])*4*pi**8/315
assert abs(M6-2600*m.zeta(6)*m.zeta(3))<m.mpf('1e-30')
assert abs(M8-32004*m.zeta(8)*m.zeta(3))<m.mpf('1e-30')
print('Higher source moments C6,C8',m.nstr(M6,25),m.nstr(M8,25))
# Direct Fourier character and weighted positivity. q small for large l, mpmath avoids cancellation.
for l in map(m.mpf,['.2','.5','1','2','4']):
    q=m.exp(-pi*l);J=m.mpf('.12')
    ns=lambda n:n*q**n/(1-q**(2*n))
    lim=1000
    norm=m.fsum([n*n*ns(n) for n in range(1,lim)])
    assert abs(norm-theta(2,0,l)**4*theta(3,0,l)**4/16)<m.mpf('1e-50')
    Z=32/(theta(2,0,l)**4*theta(3,0,l)**4)*m.fsum([ns(n)*(m.cosh(2*pi*n*l*J)-1) for n in range(1,lim)])
    assert abs(Z-m.re(char(J,l)))<m.mpf('1e-50')
    for k in [2,3,5,8]:assert m.fsum([n**(2*k)*ns(n) for n in range(1,lim)])/norm>1
print('Exact-source Fourier ratios and higher positive moments verified')
# J^10: cusp contribution at weight 8 (period q=e^(-pi*l)).
def f8(l):return eta(l)**8*eta(l/2)**8
for l in map(m.mpf,['.3','.8','1.7','3.5']):
    q=m.exp(-pi*l);B=theta(2,0,l)**4*theta(3,0,l)**4;E=E4(l)
    assert abs(f8(l)-B*(E-B)/16)<m.mpf('1e-50')
    coeff_a4=2*E**2/14175+17*E*B/945+5*B**2/63
    expected=-m.mpf(58)/240975*E**2+m.mpf(92)/240975*E4(l/2)**2+m.mpf(16)/153*f8(l)
    assert abs(coeff_a4-expected)<m.mpf('1e-50')
    S11=m.fsum([n**11*q**n/(1-q**(2*n)) for n in range(1,1000)])
    Z10=32/B*(2*pi*l)**10/m.factorial(10)*S11
    assert abs(Z10/(4*(pi*l)**10)-coeff_a4)<m.mpf('1e-45')
# Stable weight-8 Mellin, separate the light constant before integration.
def f8stable(l):return f8(l) if l>=1 else 16/l**8*eta(1/l)**8*eta(2/l)**8
Lf=(pi**10/m.gamma(10))*m.quad(lambda l:l**9*f8stable(l),[0,.25,1,4,15,50])
C10=(m.mpf(4519200)/17)*m.zeta(10)*m.zeta(3)+(m.mpf(2580480)/17)*Lf
numeric=4*pi**10*m.quad(lambda l:l**9*(-m.mpf(58)/240975*e4stable(l)**2+m.mpf(92)/240975*e4stable(l/2)**2+m.mpf(16)/153*f8stable(l)-m.mpf(2)/14175),[0,.25,1,4,15,50])
assert abs(C10-numeric)<m.mpf('1e-28')
print('J10, L(f8,10)',m.nstr(C10,25),m.nstr(Lf,25))
