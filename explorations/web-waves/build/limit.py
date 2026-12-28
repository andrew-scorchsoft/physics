"""Check of Lemma 2: sqrt(m) Phi(m)^2/Phi(4m), divided by its flat value, tends to X, so R times it tends to 1."""
import numpy as np
import profile as P
from math import factorial,sqrt,sinh
def Phi(a,m,K=60):
    i=P.I(a,K,400); A=6*i[0]; return 1+sum(i[k-1]/A**k*m**k for k in range(1,K+1))
fl=lambda m:sinh(sqrt(m))/sqrt(m)
for z in(1,2,5):
    a=P.lcdm(z)[0]; q,R=P.p(a)
    print(z,'links %.4f'%R,[(m,round(float(R*Phi(a,m)**2/Phi(a,4*m)/(fl(m)**2/fl(4*m))),4)) for m in(5,20,50,100,200)])
