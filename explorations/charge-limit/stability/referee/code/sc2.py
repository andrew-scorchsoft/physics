import sys,numpy as np,warnings;warnings.filterwarnings('ignore')
from sphere import *
from numpy.polynomial import chebyshev
De=int(sys.argv[1]);q=float(sys.argv[2])
def interp(S,T,X):
    B=chebyshev.chebvander(2*T.y-1,S.N-1)@np.linalg.inv(chebyshev.chebvander(2*S.y-1,S.N-1))
    return (B@X.reshape(5,S.N).T).T.ravel()
S=Sph(36,De,q);X=S.onset(.02);prev=None
targets=[float(x) for x in sys.argv[3].split(',')];f0=.02;h=.04;saved={}
fs=sorted(set(list(np.arange(.02,max(targets),h))+targets))
p=None
for f0 in fs:
    g=X if p is None else X+(X-prev)*(f0-p[1])/(p[1]-p[0])
    Y=S.solve(g,f0);p=(p[1] if p else f0-1,f0);prev,X=X,Y
    if f0 in targets:
        for N in (36,56,80):
            T=Sph(N,De,q);Z=T.solve(interp(S,T,Y),f0) if N!=36 else Y
            v=Z.reshape(5,N);l=T.rates(Z,cut=15)
            c=[x for x in l if min(abs(x.real),abs(x.imag))>1e-6 and x.imag>0]
            print(f0,N,'mu %.8f Q %.8f'%(v[4][-1],v[3][-1]),'real growing',np.round([x.real for x in l if x.real>1e-6 and abs(x.imag)<1e-6],6),'complex',np.round(c,4),'low im',np.round(sorted(set(np.round(abs(l.imag[abs(l.imag)>1e-6]),6)))[:3],5),flush=True)
