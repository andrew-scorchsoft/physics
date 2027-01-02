"""Exact rational derivative bounds for the D461 q=1 seam pentagon."""
from fractions import Fraction as F
A, B, Bp = F(59,1000), F(31,1000), F(41,10000)
Rmax, dmax, x0max = F(37,105), F(1,105), F(144,1369)
assert Rmax/6 < A
assert (Rmax/2+dmax)/6 < B
assert dmax/(3*(1-2*x0max)) < Bp
assert 2*A/(1-B) < F(1,8)
assert 2*A*(A+2*B)*Bp/(1-B)**2 < F(1,10000)
assert (1-A)-A*(1+Bp) > F(88,100)
assert 1/(1+A/(1-B)) > F(8,10)
assert 2*(1-A*B)/(1+A+A*B)**2 > F(17,10)
assert 1/(1-A)**2 < F(113,100)
assert F(88,100)*F(17,10) > F(1,10000)*F(113,100)
n=0
for a in (3,4,5,8,12,20):
    R=F(4*a*a+1,a*(4*a*a-1))
    delta=F(1,a*(4*a*a-1))
    x0=F(16*a*a,(4*a*a+1)**2)
    for x in (x0,F(1,3),F(1,2),F(2,3),1-x0):
        aa=R/(2*a)
        bb=(R/2+delta*(1-2*x)/(1-2*x0))/(2*a)
        bp=-delta/(a*(1-2*x0))
        assert 0<aa<A and 0<bb<B and abs(bp)<Bp
        for q in (F(1,4),F(1,2),F(1)):
            pplus=x*aa*q/(1+bb*q)
            pminus=-x*aa*q/(1-bb*q)
            D=1+aa*q+(aa*bb-bb**2)*q*q
            u0=2*aa*q/D
            u2=(1-x)/(1-pplus)
            u3=(x-pminus)/(1-pminus)
            u1=(x-pplus)*(1-pminus)/((1-pplus)*(x-pminus))
            u4=(1-pplus)/(1-pminus)
            assert 0<u0<F(1,8) and u1>1-u0 and u4>1-u0
            u0q=2*aa*(1-(aa*bb-bb**2)*q*q)/D**2
            u2q=(1-x)*x*aa/(1+bb*q)**2/(1-pplus)**2
            assert u0q>F(17,10)*aa and 0<=u2q<F(113,100)*aa
            if q==1:
                pp=aa/(1+bb)-x*aa*bp/(1+bb)**2
                pm=-aa/(1-bb)-x*aa*bp/(1-bb)**2
                u0x=-2*aa*(aa-2*bb)*bp/D**2
                u2x=(-(1-pplus)+(1-x)*pp)/(1-pplus)**2
                u3x=((1-pminus)+(x-1)*pm)/(1-pminus)**2
                assert abs(u0x)<F(1,10000) and u2x<-F(88,100) and u3x>F(8,10)
                assert u0x*u2q-u2x*u0q>0
            n+=1
assert n==90
print("D461 exact rational seam separation and counterclockwise orientation bounds; 90 fixtures pass.")
