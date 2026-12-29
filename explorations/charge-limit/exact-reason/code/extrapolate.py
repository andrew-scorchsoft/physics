import numpy as np
from itertools import combinations
D=np.array([2,4,5,6,7.]);r=np.array([.98220,.98566,.99513,.99990,1.00218])
c=.05136
y=(r-1)*D;x=1/D
print('y',y)
T=[8,10,12,15,16,20]
def anch(ix,name):
    A=np.vander(x[ix],len(ix),increasing=True)*x[ix][:,None];k=np.linalg.solve(A,y[ix]-c)
    print(name,'anch coef',k.round(3),[ (t,round(1+(c+sum(k[j]/t**(j+1) for j in range(len(k))))/t,5)) for t in T])
def free(ix,name):
    k=np.linalg.solve(np.vander(x[ix],len(ix),increasing=True),y[ix])
    print(name,'free coef',k.round(3),[ (t,round(1+sum(k[j]/t**j for j in range(len(k)))/t,5)) for t in T])
for ix in ([3,4],[2,3,4],[1,2,3,4],[0,1,2,3,4]):
    ix=np.array(ix);anch(ix,str(D[ix]));free(ix,str(D[ix]))
# best climbed
for d,rr in ((4,.98990),(5,.99795),(6,1.00178)):print('best',d,(rr-1)*d)
# star sanity: same procedure on global stars, true at 10,20
ds=np.array([4,5,6,7.]);
print('--- sensitivity to c')
for cc in(-.1,-.05,0,.03,.05136,.08,.11):
  for ix in ([2,3,4],[1,2,3,4]):
    ix=np.array(ix);A=np.vander(x[ix],len(ix),increasing=True)*x[ix][:,None];k=np.linalg.solve(A,y[ix]-cc)
    print(cc,len(ix),k.round(2),[(t,round(1+(cc+sum(k[j]/t**(j+1) for j in range(len(k))))/t,5)) for t in(8,10,12,16,20)])
