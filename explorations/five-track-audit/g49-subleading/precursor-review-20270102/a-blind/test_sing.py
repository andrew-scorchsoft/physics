"""individual tuples are singular as eps1-eps2=2d ->0"""
import nek
from nek import *
mp.dps=40; nek.SGN=-1
a=[mpf('0.37'),mpf('-1.13')]
for k in (2,3,4):
    for Y in tuples(k,2):
        v=[dm2Z(a,Y,mpf(10)**-e) for e in (4,5)]
        print(k,Y,[mp.nstr(x,8) for x in v],'scaling power', mp.nstr(mp.log10(abs(v[1]/v[0])),4))
