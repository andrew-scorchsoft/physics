"""Check the one-sided inequalities in COST134 without floating point."""
from fractions import Fraction as Q
from math import comb, factorial, ceil

def square_integral():
    def product(p):
        return sum(Q((-1)**j*comb(p,j),8*(2*j+3)) for j in range(p+1))
    r=Q(5,4)
    return (product(74)-2*product(87)+product(100))*16*(2*r)**2*(
        2*r**4*(Q(1,5)-Q(1,9))+4*r**2/3+1)

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    assert square_integral()>Q(196,100000)
    exp1=sum(Q(1,factorial(j)) for j in range(10))
    assert exp1**3>20 and 1-2/(exp1+Q(11,10*factorial(10)))<Q(265,1000)
    # log(1.81) by the first two positive terms of twice atanh.
    z=Q(81,281)
    loglo=2*(z+z**3/3)
    assert loglo>Q(59,100)
    for k,lower in [(1,Q(336,100)),(16,220000),(256,14000000000)]:
        x=Q(1149,1000*k*k)
        bound=2*loglo/(Q(265,1000)*x*x)
        assert bound>lower
        raw=ceil(24*(1+Q(1,k))*k*k/Q(196,100000))
        if k==256:
            assert raw<810000000
        print("a = 1/",k,"wave needs more than",int(bound),"raw sufficient",raw)
