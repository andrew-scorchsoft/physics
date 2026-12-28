import pickle,sys,numpy as np; sys.argv=sys.argv
from light import profof
x=np.arange(-2.5,6.1,.5); R=np.exp(x); print('lnR   ',' '.join('%6.1f'%v for v in x))
for f in sys.argv[1:]:
    d=pickle.load(open(f,'rb')); n=d['n']; n=n if isinstance(n,list) else [[1.,1.,n]]; m=R*d['a']*profof(n)(R); xx=np.linspace(-3,3,2001); mm=np.exp(xx)*profof(n)(np.exp(xx)); K=d['d']['Kpos']; print('%-22s q %.5f peak R*mu %.3f at R %.3f, core at R %.2f (ratio %.2f)\n       '%(f[4:],d['q']/d['De'],mm.max()*d['a'],np.exp(xx[mm.argmax()]),K,K/np.exp(xx[mm.argmax()])),' '.join('%6.3f'%v for v in m))
