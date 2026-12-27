# dust limit near x=1 and near sqrt2, small starting star
from t4 import *
import t4
def branch2(x,ys):
    ro=np.log(((1+np.sqrt(4-3/x**2))/3)**2);q=ro;out=[];prev=None
    for y in ys:
        qn=root(x,y,q if prev is None else 2*q-prev,.12) 
        if qn is None: qn=root(x,y,q,.5)
        if qn is None: break
        prev,q=q,qn;o=dust(np.exp(q),x,y,1e-11);out.append((y,np.exp(q),o[1]))
    return np.array(out)
for x in [1.001,1.003,1.01,1.02,1.05]:
    e=np.sqrt(x*x-1);r=branch2(x,e*np.linspace(.02,1.2,160)**1.0);print(x,'n',len(r),'first',r[0],'last y/e,R0,a',r[-1,0]/e,r[-1,1:],'max',r[:,2].max(),flush=True)
