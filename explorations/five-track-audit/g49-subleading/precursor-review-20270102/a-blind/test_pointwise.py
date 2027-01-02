import nek,sys
from nek import *
mp.dps=60
d=mpf(10)**-14
ok=0
for sg in (1,-1):
    nek.SGN=sg
    a=[mpf('0.37'),mpf('-1.13')]
    b=brute(a,2,d,3); r=reduced(a,2,3)
    print(sg,[mp.nstr(x,12) for x in b]); print('  ',[mp.nstr(x,12) for x in r])
    b=brute(a,1,d,3); r=reduced(a,1,3)
    print(sg,[mp.nstr(x,12) for x in b]); print('  ',[mp.nstr(x,12) for x in r])
