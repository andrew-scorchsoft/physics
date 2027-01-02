"""theta^8 components of the weight-2 superfields at on-shell bosonic points, compared with the F-terms."""
from comp import *
from crit import unpack
import pickle
z,pts=pickle.load(open('pts_k2.pkl','rb')); rows=[]
G=Alg(8,False)
for i in [2,6,13,19,28]:
    f=unpack(pts[i],2); M=model(2,G); g=[[G.gen(4*a+A,[[1.]]) for A in range(4)] for a in(0,1)]
    F=M.flow(load(f,G),g,8); m=G.mul
    Nw=ep[0][1]*(m(F['wb',0][:,:,:2],F['w',1][:,:2])-m(F['wb',1][:,:,:2],F['w',0][:,:2]))
    Nv=(m(F['wb',0][:,:,2:],F['w',1][:,2:])-m(F['wb',1][:,:,2:],F['w',0][:,2:]))
    X2=0;T2=0
    for (A,C,E,Q),s in E4:
        if A<C and E<Q: X2=X2+s*tr(m(F['X',A,C],F['X',E,Q])); T2=T2+s*m(tr(F['X',A,C]),tr(F['X',E,Q]))
    u=np.array([1.1+.3j,.4-.8j]); g4,M4,F4=Fflow(f,2,u); T=top(Fterms(M4,F4,u))
    v=[x[-1,0,0] for x in(Nw,Nv,X2,T2)]; print(i,'Q^8 Nw %s Nv %s trX2 %s (trX)^2 %s'%tuple(np.round(v,7)),'mm',np.round(T['mm'],7),'ratio Nv/mm',v[1]/T['mm'],'X2/mm',v[2]/T['mm'],flush=True); rows.append((v,T['mm']))
r=[a[0][1]/a[1] for a in rows]+[]; r2=[a[0][2]/a[1] for a in rows]
assert np.allclose(r,r[0],rtol=1e-5) and np.allclose(r2,r2[0],rtol=1e-5) and all(abs(a[0][0])<1e-7 and abs(a[0][3])<1e-7 for a in rows)
