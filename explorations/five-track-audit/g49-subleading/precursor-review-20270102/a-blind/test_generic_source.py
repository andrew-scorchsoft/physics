"""U(1) functional identity with a generic multiplicative source W_Y=exp(sum_s g(chi_s)),
g(x)=h(x)+h(x+2i)-h(x+i e1)-h(x+i e2), h random meromorphic.  Tests alpha,beta for all p*q=k, k<=14."""
import nek; from nek import *
import random
mp.dps=50; nek.SGN=-1; random.seed(5)
cs=[(mpf(random.uniform(-3,3)),mpc(random.uniform(-2,2),random.uniform(-3,-1))) for _ in range(4)]
hf=lambda x: sum(c/(x-b) for c,b in cs)+mpf('0.2')*mp.sin(x/7)
a=[mpf('0.3')]; d=mpf(10)**-13; e1,e2=1+d,1-d
def W(P,Q): return mp.exp(-hf(a[0]+1j*P)-hf(a[0]+1j*Q)+hf(a[0])+hf(a[0]+1j*(P+Q)))
for k in range(1,15):
    tot=mpc(0)
    for Y in partitions(k):
        z=dm2Z(a,(Y,),d); s=mpc(0)
        for al,row in enumerate(Y):
            for be in range(row):
                c=a[0]+1j*(al*e1+be*e2); s+=hf(c)+hf(c+2j)-hf(c+1j*e1)-hf(c+1j*e2)
        tot+=z*mp.exp(s)
    r=mpc(0);h=mpf(10)**-16
    for p in range(1,k+1):
        if k%p or p*p>k: continue
        q=k//p; r+=-mpf(2)*(p+q)/(p*q)/(2 if p==q else 1)*W(p,q)
        r+=-mpf(2)*(p-q)/(p*q)*(W(p*(1+h),q*(1-h))-W(p*(1-h),q*(1+h)))/(2*h)
    print(k,mp.nstr(tot,12),mp.nstr(abs(tot-r),3),flush=True)
