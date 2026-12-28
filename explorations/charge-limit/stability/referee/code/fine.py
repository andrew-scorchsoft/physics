import sys,numpy as np,warnings;warnings.filterwarnings('ignore')
from sphere import *
from scipy.interpolate import CubicSpline
De=int(sys.argv[1]);q=float(sys.argv[2]);N=int(sys.argv[3]);f1=float(sys.argv[4]);h=float(sys.argv[5])
S=Sph(N,De,q);X=S.onset(h);prev=None;T=[]
for f0 in np.arange(h,f1,h):
    g=X if prev is None else 2*X-prev
    try: Y=S.solve(g,f0)
    except Exception as ex: print(f0,ex);break
    prev,X=X,Y;v=Y.reshape(5,N);l=S.rates(Y,cut=30)
    r=[x.real for x in l if x.real>1e-5 and abs(x.imag)<1e-5];im=sorted(abs(l.imag[(abs(l.imag)>1e-5)&(abs(l.real)<1e-5)]))
    # lam^2 of the soft mode
    l2=r[0]**2 if r else -im[0]**2
    cx=[x for x in l if x.real>1e-5 and x.imag>1e-5]
    T.append((f0,v[4][-1],v[3][-1],l2,len(r),len(cx)))
T=np.array(T);np.save('fine_%d_%g.npy'%(De,q),T)
def z(x,y): 
    c=CubicSpline(x,y);return [r for r in c.roots() if x[0]<r<x[-1]]
def ext(x,y):
    c=CubicSpline(x,y).derivative();return [r for r in c.roots() if x[0]<r<x[-1]]
x=T[:,0];print('De',De,'q',q);print(' turn of mu at f0=',ext(x,T[:,1])[:3]);print(' turn of Q at',ext(x,T[:,2])[:3]);print(' lam^2 zero at',z(x,T[:,3])[:3]);print('real growing',T[:,4].astype(int),'complex count',T[:,5].astype(int))
