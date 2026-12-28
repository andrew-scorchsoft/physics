from inv import *
from scipy.optimize import nnls
kp=np.loadtxt(BASE+'/state/kretpub.dat');rows=[];pub=[]
F=(None,0.99501,0.99,0.985,0.98,0.975,0.97,0.965,0.962,0.96,0.9585,0.957,0.9562);D=[]
for f in F:
    fn='mw_a8.5' if f is None else f'C8.5_q{f}'
    u,q,a,sp=load(fn);g=mk(*sp);d,x,y=invs(g,u,q,a);D.append((d,x,y));i=d['K'].argmax();rows.append([d[k][i] for k in('U4','W4','ab4','KG4')]);pub.append(np.interp(q/2,kp[:,0],kp[:,1]))
A=np.array(rows);pub=np.array(pub)
for nm,M in {'U4,W4,ab4,KG4':A,'+const':np.c_[A,np.ones(len(A))]}.items():
    c,r,_,_=np.linalg.lstsq(M/pub[:,None],np.ones(len(pub)),rcond=None);print(nm,c.round(3),'rel err',np.abs(M@c/pub-1).max())
C2=[d['C2'][d['K'].argmax()] for d,_,_ in D];R2=[d['Ric2'][d['K'].argmax()] for d,_,_ in D];RR=[d['Rs'][d['K'].argmax()]**2 for d,_,_ in D]
for nm,cols in {'C2,Ric2,R^2':(C2,R2,RR),'C2,Ric2':(C2,R2),'Ric2,R2':(R2,RR),'R2 only':(RR,),'Ric2 only':(R2,),'Ric2,1':(R2,np.ones(13)),'R^2,1':(RR,np.ones(13)),'K,1':(A.sum(1),np.ones(13))}.items():
    M=np.array(cols).T;c=np.linalg.lstsq(M/pub[:,None],np.ones(13),rcond=None)[0];print(nm,c.round(4),'rel err',np.abs(M@c/pub-1).max())
# does Kpub(q) = Kours at shifted parameter? find effective q' with Kours(q')=Kpub+? 
qs=np.array([1. if f is None else f for f in F]);K=A.sum(1);print(np.c_[qs,pub,K,1/pub,1/K,K-pub])
# amplitude at q_W where K=407
