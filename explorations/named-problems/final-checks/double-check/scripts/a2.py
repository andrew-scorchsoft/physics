import sys; sys.path.insert(0,'./')
from lib import *
np.set_printoptions(precision=3,suppress=True,linewidth=190)
for s in range(3):
  t,r,p,v=S[s]; tau=np.sqrt(np.maximum(t*t-r*r,0)); one=(p==1).all(1)
  print('s',s,'sorted t',np.all(np.diff(t)>0),'phi==1:',one.sum(),'t max %.3f, tau max %.3f, r max %.3f'%(t[one].max(),tau[one].max(),r[one].max()),'non-one: tmin %.3f taumin %.3f'%(t[~one].min(),tau[~one].min()), 'outside diamond',(r>np.minimum(t,T-t)+1e-9).sum(), 'expected N',np.pi*T**4/24)
print('\nBy proper time from bottom tip, all elements')
te=np.array([1,1.5,2,2.5,3,3.5,4,4.5,5,5.5,6,6.5,7,7.5,8,8.5,9,9.5,10,10.5,11,12])
for s in range(3):
  t,r,p,v=S[s]; tau=np.sqrt(np.maximum(t*t-r*r,0)); b=np.digitize(tau,te)-1
  rows=[]
  for i in range(len(te)-1):
    q=p[b==i]; rows.append([te[i],len(q),*np.sqrt((q**2).mean(0)),*q.mean(0),*np.median(q,axis=0),*q.std(0),*np.median(np.abs(q-np.median(q,axis=0)),axis=0)*1.4826])
  print('s',s,'tau n | rms3 | mean3 | median3 | sd3 | robust sd3'); print(np.array(rows))
