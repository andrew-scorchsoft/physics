import sys; sys.path.insert(0,'./')
from lib import *
np.set_printoptions(precision=3,suppress=True,linewidth=190)
rms=lambda x: np.sqrt(np.mean(x**2,0))
TA=[np.sqrt(np.maximum(S[s][0]**2-S[s][1]**2,0)) for s in range(3)]
# 1 proper time fits, exponential vs power law, sd about the own mean in fine tau bins
print('rates in proper time, all elements, bins 0.5: exp rate and power index with SSR in log')
e=np.arange(6,11.51,.5); x=(e[:-1]+e[1:])/2
for col in (2,3):
 for k in (1,2):
  for lo in (6,7):
   R=[]
   for s in range(3):
    y=np.array([S[s][col][(TA[s]>=a)&(TA[s]<a+.5),k].std() for a in e[:-1]]); u=x>lo; x1,y1=x[u],np.log(y[u])
    p1=np.polyfit(x1,y1,1,full=True); p2=np.polyfit(np.log(x1),y1,1,full=True); R.append((p1[0][0],p2[0][0],p1[1][0]*1e3,p2[1][0]*1e3))
   R=np.array(R); print(['','','count','vol'][col],'K5K7'[2*k-2:2*k],'tau>',lo,'exp',R[:,0],'power',R[:,1],'SSR x1000 exp',R[:,2],'pow',R[:,3],'| mean exp %.3f +- %.3f'%(R[:,0].mean(),R[:,0].std(ddof=1)/3**.5))
# 2 same tau, different position: rms in tau slice by rapidity
print('sd at fixed tau by rapidity |eta| quartile (is it Lorentz invariant?)')
for k in (1,2):
 for a in (5,6,7,8,9):
  L=[]
  for s in range(3):
    t,r=S[s][:2]; q=(TA[s]>=a)&(TA[s]<a+1); et=np.arctanh(np.clip(r[q]/t[q],0,1-1e-12)); f=S[s][2][q,k]; Q=np.quantile(et,[0,.1,.25,.5,.75,1])
    L.append([f[(et>=Q[i])&(et<=Q[i+1])].std() for i in range(5)])
  print('K5K7'[2*k-2:2*k],a,np.array(L).mean(0),'eta edges s2',Q)
# 3 near-top/side: at fixed tau, by distance to top/upper cone
print('fixed tau slice, closest to upper cone (v=T-t-r) small vs large')
for a in (6,7,8,9):
  L=[]
  for s in range(3):
    t,r=S[s][:2]; q=(TA[s]>=a)&(TA[s]<a+1); v=(T-t-r)[q]; f=S[s][2][q]; md=np.median(v)
    L.append(np.r_[f[v<md].std(0)[1:],f[v>=md].std(0)[1:]])
  print(a,'near (K5,K7) far (K5,K7)',np.array(L).mean(0))
# 4 bootstrap of tube result: iid, and block (dt=.1 cells x r thirds, dt=.25 blocks)
rng=np.random.default_rng(2)
def boot(db,nr,B=1000):
  out=np.zeros((B,3,2,3))
  for s in range(3):
    t,r,p,_=S[s]; m=tube(t,r); t,r,p=t[m],r[m],p[m]; rel=r/(.4*np.minimum(t,T-t)+.3)
    sq=[]
    for a in W0:
      q=(t>=a)&(t<a+1.25)
      b=np.floor((t[q]-a)/db).astype(int)*nr+np.minimum((rel[q]**3*nr).astype(int),nr-1) if db else np.arange(q.sum())
      _,b=np.unique(b,return_inverse=True); n=np.bincount(b); z=np.array([np.bincount(b,p[q,k]**2) for k in (1,2)]); sq.append((n,z))
    for i in range(B):
      Y=[]
      for n,z in sq:
        j=rng.integers(0,len(n),len(n)); Y.append(np.log(z[:,j].sum(1)/n[j].sum())/2)
      Y=np.array(Y)
      for h,u in enumerate((slice(0,7),slice(3,7),slice(3,6))): out[i,s,:,h]=np.polyfit(C[u],Y[u],1)[0]
  return out.std(0)
print('bootstrap sd [K][all,last4,w4-6] per sprinkling'); print('iid',boot(0,1)); print('cells .125 x3',boot(.125,3)); print('t-blocks .25',boot(.25,1))
# 5 noise correlation: is the tube noise shared? variance of 0.2-bin mean vs sd^2/n
print('collective part: var of tube bin mean x n / element var (1=independent)')
ed=np.arange(6,T-.5,.2)
for s in range(3):
  t,r,p,_=S[s]; m=tube(t,r); 
  for k in (1,2):
    z=[]
    for a in ed:
      f=p[m&(t>=a)&(t<a+.2),k]; z.append((f.mean(),f.std(),len(f)))
    z=np.array(z); print(s,k,'%.2f'%np.mean(z[:,0]**2*z[:,2]/z[:,1]**2), end='  ')
print()
# 6 expected noise floor of the published statistic: shuffle signs/centred values
for k in (1,2):
  A=[]
  for i in range(300):
    M=[]
    for s in range(3):
      pass
    break
edges=np.arange(0,T+.2,.2); c=(edges[:-1]+edges[1:])/2
F=np.zeros((300,7,3)); Mreal=[]
cells=[]
for i,cc in enumerate(c):
  if cc<2.5 or cc>11.3: continue
  cells.append((cc,[S[s][2][tube(*S[s][:2])&(S[s][0]>=edges[i])&(S[s][0]<edges[i+1])] for s in range(3)]))
for b in range(300):
  vals=[]
  for cc,L in cells:
    vals.append(np.mean([np.median((x-np.median(x,0))[rng.integers(0,len(x),len(x))],0) for x in L],0))
  vals=np.array(vals); cs=np.array([q[0] for q in cells])
  F[b]=[rms(vals[(cs>=a)&(cs<a+1.25)]) for a in W0]
print('noise floor of published median signal K5',np.sqrt((F**2).mean(0))[:,1],'K7',np.sqrt((F**2).mean(0))[:,2])
