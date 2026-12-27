import sys; sys.path.insert(0,'./')
from lib import *
np.set_printoptions(precision=3,suppress=True,linewidth=170)
print('T',T,'windows',W0)
edges=np.arange(0,T+.2,.2); c=(edges[:-1]+edges[1:])/2
for name,col in (('count',2),('volume',3)):
  M=np.full((3,len(c),3),np.nan); N=np.zeros((3,len(c)))
  for s in range(3):
    t,r=S[s][:2]; m=tube(t,r); b=np.digitize(t,edges)-1
    for i in range(len(c)):
      q=m&(b==i); N[s,i]=q.sum()
      if q.sum()>0: M[s,i]=np.median(S[s][col][q],axis=0)
  mm=np.nanmean(M,axis=0)
  for w in (1.25,):
    A=np.array([np.sqrt(np.nanmean(mm[(c>=a)&(c<a+w)]**2,axis=0)) for a in W0])
    P=np.array([[np.sqrt(np.nanmean(M[s][(c>=a)&(c<a+w)]**2,axis=0)) for a in W0] for s in range(3)])
  print(name,'published procedure amps\n',A.T)
  print('rates 7win',[round(slope(C,A[:,k]),3) for k in range(3)],'first6',[round(slope(C[:6],A[:6,k]),3) for k in range(3)],'last4',[round(slope(C[3:],A[3:,k]),3) for k in range(3)])
  print('per sprinkling medians rate',[[round(slope(C,P[s,:,k]),3) for k in range(3)] for s in range(3)])
  if col==2: print('N per bin',N.mean(0))
  for s in range(3):
    t,r=S[s][:2]; m=tube(t,r)
    R=np.array([np.sqrt(np.mean(S[s][col][m&(t>=a)&(t<a+1.25)]**2,axis=0)) for a in W0])
    n=[int((m&(t>=a)&(t<a+1.25)).sum()) for a in W0]
    print(name,'s',s,'n',n)
    for k,nm in enumerate(('BD','K5','K7')):
      y=R[:,k]; print('  ',nm,y,'all %.3f last4 %.3f w4-6 %.3f'%(slope(C,y),slope(C[3:],y[3:]),slope(C[3:6],y[3:6])))
