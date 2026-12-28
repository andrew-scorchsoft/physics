import sys; sys.argv=['x','8','1']
from zero2 import *
def root(D,q,flo,fhi,A0lo,A0hi):
    def m(f):
        g=A0lo+(A0hi-A0lo)*(f-flo)/(fhi-flo)
        for w in(1e-5,1e-4,4e-4,2e-3):
            if run(D,q*D,f,g-w,xmax=14)[0]<=0 and run(D,q*D,f,g+w,xmax=14)[0]>0:
                return meas(D,q,f,np.array([g-w,g+w]))
    for _ in range(14):
        f=.5*(flo+fhi); o=m(f)
        if o['A']!=o['A'] or o['A']<0: fhi=f;A0hi=o['A0'] ; k=o
        else: flo=f;A0lo=o['A0'];k2=o
    show(k);show(k2)



root(10,1.02,.261,.262,.863412,.863381)
