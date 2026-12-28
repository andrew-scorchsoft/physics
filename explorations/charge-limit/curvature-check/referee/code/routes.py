# all on-axis routes: j curvatures from the metric, rest solved from a subset of the 3 Ricci equations; 7 leftover patterns
import sys;sys.path.insert(0,'code')
import numpy as np,itertools
from form import *
qs=[1.,.99,.98,.97];D=[np.load(f'm_20_64_{q:.4f}.npz') for q in qs];y=D[0]['y'];x,k=np.loadtxt('pub_v3.txt').T;pub=np.interp(qs,x,k)
M=np.array([[1,2,0,0],[1,0,2,0],[0,1,1,1.]]) # T,Y,X on (ty,tx,yx,xp)
names=['ty','tx','yx','xp'];wt=np.array([1,2,2,1.]);res=[];cnt=0
for m2,pw,n in itertools.product((-2,4),(2,4),(2.,1.)):
    for j in range(1,5):
        for met in itertools.combinations(range(4),j):
            un=[i for i in range(4) if i not in met]
            for eq in itertools.combinations(range(3),len(un)):
                A=M[np.ix_(eq,un)]
                if len(un) and abs(np.linalg.det(A))<1e-9: continue
                cnt+=1;v=[]
                for d in D:
                    s=d['s'];K=np.zeros((4,len(y)));KM=np.array([s[0],s[1],s[3],s[5]]);K[list(met)]=KM[list(met)]
                    E2=s[7];g_,p_,f_=s[8:11] if pw==2 else s[11:14];R=np.array(ricci(E2,g_,p_,f_,m2,n))
                    if len(un): K[un]=np.linalg.solve(A,R[list(eq)]-M[np.ix_(eq,met)]@K[list(met)])
                    v.append((4*wt@K**2).max())
                res.append((abs(np.array(v)/pub-1).max(),(m2,pw,n),[names[i] for i in met],['TYX'[i] for i in eq],np.round(v,1)))
res.sort(key=lambda r:r[0]);print(cnt,'formulas; pub',pub)
for r in res[:8]: print(r)
print('--- v1 alone, own settings (m2=4, Phi^4, n=1 as printed; n=2 consistent)')
qs=[1.,.97,.94,.92];D=[np.load(f'v1i_20_44_{q:.4f}.npz') for q in qs];y=D[0]['y'];x,k=np.loadtxt('pub_v1.txt').T;pub=np.interp(qs,x,k);res=[]
for n in(1.,2.):
    for j in range(1,5):
        for met in itertools.combinations(range(4),j):
            un=[i for i in range(4) if i not in met]
            for eq in itertools.combinations(range(3),len(un)):
                A=M[np.ix_(eq,un)]
                if len(un) and abs(np.linalg.det(A))<1e-9: continue
                v=[]
                for d in D:
                    s=d['s'];K=np.zeros((4,len(y)));KM=np.array([s[0],s[1],s[3],s[5]]);K[list(met)]=KM[list(met)]
                    g_,p_,f_=s[11:14];R=np.array(ricci(s[7],g_,p_,f_,4,n))
                    if len(un): K[un]=np.linalg.solve(A,R[list(eq)]-M[np.ix_(eq,met)]@K[list(met)])
                    v.append((4*wt@K**2).max())
                res.append((abs(np.array(v)/pub-1).max(),n,[names[i] for i in met],['TYX'[i] for i in eq],np.round(v,2)))
        
res.sort(key=lambda r:r[0]);print(len(res),pub)
for r in res[:8]: print(r)
