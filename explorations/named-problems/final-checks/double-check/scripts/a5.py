import sys; sys.path.insert(0,'./')
from lib import *
np.set_printoptions(precision=5,suppress=True,linewidth=190)
TA=[np.sqrt(np.maximum(S[s][0]**2-S[s][1]**2,0)) for s in range(3)]
print('weighted fits of ln sd(phi) vs tau, amplitude free per sprinkling, weights from kurtosis-3 iid error (sd=1/sqrt(2n))')
for lo in (5,6,7):
  e=np.arange(lo,11.6,.25); x=(e[:-1]+e[1:])/2
  for k in (1,2):
    X=[];Y=[];V=[];G=[]
    for s in range(3):
      for a,xx in zip(e[:-1],x):
        f=S[s][2][(TA[s]>=a)&(TA[s]<a+.25),k]
        if len(f)>20: X.append(xx);Y.append(np.log(f.std(ddof=1)));V.append(1/(2*len(f)));G.append(s)
    X,Y,V,G=map(np.array,(X,Y,V,G)); w=1/np.sqrt(V)
    out=[]
    for fn in (lambda x:x,np.log):
      A=np.c_[[(G==s)*1. for s in range(3)]].T; A=np.c_[A,fn(X)]
      p,*_=np.linalg.lstsq(A*w[:,None],Y*w,rcond=None); chi=(((Y-A@p)*w)**2).sum(); cov=np.linalg.inv((A*w[:,None]).T@(A*w[:,None])); out+= [p[-1],cov[-1,-1]**.5*np.sqrt(chi/(len(Y)-4)),chi]
    print('tau>',lo,'K5K7'[2*k-2:2*k],'exp rate %.3f+-%.3f chi2 %.1f | power %.2f+-%.2f chi2 %.1f'%tuple(out),'dof',len(Y)-4)
print('local exp slope of sd in tau (between tau bins of 1), mean and sd over sprinklings')
for k in (1,2):
  L=np.array([[np.log(S[s][2][(TA[s]>=a+1)&(TA[s]<a+2),k].std()/S[s][2][(TA[s]>=a)&(TA[s]<a+1),k].std()) for a in range(3,10)] for s in range(3)]); print('K5K7'[2*k-2:2*k],'from tau 3.5..9.5',L.mean(0),L.std(0,ddof=1))
print('independence: sum over tube t-bins of n*mean^2/var, (1=independent) windows 4-7')
for s in range(3):
  t,r,p,_=S[s]; m=tube(t,r)
  for k in (0,1,2):
    z=[]
    for a in np.arange(6.25,11.2,.2):
      f=p[m&(t>=a)&(t<a+.2),k]; z.append(len(f)*f.mean()**2/f.var())
    print(s,k,'%.2f'%np.mean(z),end=' | ')
print('\nmean over 3 sprinklings: tube rms sd-over-sprinkling rates')
R=np.zeros((3,2,3)); smooth=np.zeros((3,7,2))
for s in range(3):
  t,r,p,_=S[s]; m=tube(t,r); Y=np.array([np.sqrt((p[m&(t>=a)&(t<a+1.25)]**2).mean(0)) for a in W0])
  for k in (1,2): R[s,k-1]=[slope(C,Y[:,k]),slope(C[3:],Y[3:,k]),slope(C[3:6],Y[3:6,k])]
print(R.mean(0),'\nSE',R.std(0,ddof=1)/3**.5,'\n95% t(2) half width',4.303*R.std(0,ddof=1)/3**.5)
print('last-4 minus w4-6',R[:,:,1]-R[:,:,2])
# fraction of tube mean-square carried by sprinkling-averaged tube profile, unbiased cross product between sprinklings
ed=np.arange(2.5,11.26,.25); Mn=np.array([[S[s][2][tube(*S[s][:2])&(S[s][0]>=a)&(S[s][0]<a+.25)].mean(0) for a in ed[:-1]] for s in range(3)])
x=(Mn[0]*Mn[1]+Mn[0]*Mn[2]+Mn[1]*Mn[2])/3
ms=np.mean([[ (S[s][2][tube(*S[s][:2])&(S[s][0]>=a)&(S[s][0]<a+1.25)]**2).mean(0) for a in W0] for s in range(3)],0)
print('fraction of mean square that is smooth signal, BD K5 K7 by window\n',np.array([x[5*i:5*i+5].mean(0) for i in range(7)])/ms)
