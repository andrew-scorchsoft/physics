import sys; sys.path.insert(0,'./')
from lib import *
np.set_printoptions(precision=3,suppress=True,linewidth=190)
rms=lambda x: np.sqrt(np.mean(x**2,0)); mabs=lambda x: np.median(np.abs(x),0)
def trim(x):
  c=np.quantile(np.abs(x),.95,axis=0); return np.array([rms(x[np.abs(x[:,k])<=c[k],k]) for k in range(x.shape[1])])
def run(sel,stat=rms,fld=None,W=W0,w=1.25,col=2,use=None):
  out=np.zeros((3,3,2)); nmin=[]
  idx=use if use is not None else np.arange(len(W)-4,len(W))
  for s in range(3):
    t,r=S[s][:2]; f=S[s][col] if fld is None else fld[s]
    m=sel(t,r); Y=[]
    for a in W: q=m&(t>=a)&(t<a+w); Y.append(stat(f[q])); nmin.append(q.sum())
    Y=np.array(Y); x=W+w/2
    for k in (1,2): out[s,0,k-1]=slope(x,Y[:,k]); out[s,1,k-1]=slope(x[idx],Y[idx,k]); out[s,2,k-1]=slope(x[idx[:-1]],Y[idx[:-1],k])
  return out,min(nmin)
def show(nm,o):
  o,n=o; print(f'{nm:38s} nmin {n:5d} | K5 all',o[:,0,0],'last',o[:,1,0],'last-less-final',o[:,2,0],'| K7 all',o[:,0,1],'last',o[:,1,1],'llf',o[:,2,1])
show('base',run(tube)); show('volume weights',run(tube,col=3))
show('median |phi|',run(tube,mabs)); show('trim top 5% |phi|',run(tube,trim))
for R in (.3,.5,.8,1.,1.5): show(f'fixed radius {R}',run(lambda t,r:r<R))
for a,b in ((.2,.15),(.2,.3),(.4,0),(.6,.3),(.8,.2),(1,0)): show(f'tube {a} {b}',run(lambda t,r:tube(t,r,a,b)))
h=lambda t:.4*np.minimum(t,T-t)+.3
show('inner half of tube radius',run(lambda t,r:r<.5*h(t))); show('outer half',run(lambda t,r:(r<h(t))&(r>=.5*h(t))))
show('r 0.3-0.8 shell',run(lambda t,r:(r>.3)&(r<.8)))
show('r 1-2 shell (win to 10)',run(lambda t,r:(r>1)&(r<2),W=W0[:-1],use=np.arange(3,6)))
for st in (2.,2.25,2.75,3.,3.25):
  W=np.arange(st,T-1.7,1.25); show(f'start {st} last t {W[-1]+1.25:.2f}',run(tube,W=W,use=np.where(W>=5.9)[0]))
for w in (.6,1.,1.6,2.):
  W=np.arange(2.5,T-.5-w+.3,w); show(f'width {w} n {len(W)}',run(tube,W=W,w=w,use=np.where(W>=5.9)[0]))
# equal counts per window: subsample 151
rng=np.random.default_rng(1); acc=[]
for _ in range(300):
  res=np.zeros((3,2))
  for s in range(3):
    t,r,p,_v=S[s]; m=tube(t,r); Y=[]
    for a in W0[3:]:
      q=np.where(m&(t>=a)&(t<a+1.25))[0]; Y.append(rms(p[rng.choice(q,150,False)]))
    Y=np.array(Y); res[s]=[slope(C[3:],Y[:,k]) for k in (1,2)]
  acc.append(res)
acc=np.array(acc); print('150 per window, last4: mean\n',acc.mean(0),'\nsd\n',acc.std(0))
# smooth removal: smooth = mean of field over OTHER sprinklings in tau bins 0.1 (all rapidities), or t-bin tube means
def smooth_other(col,dt=.15):
  e=np.arange(0,T+dt,dt); out=[]
  prof=[]
  for s in range(3):
    t,r=S[s][:2]; ta=np.sqrt(np.maximum(t*t-r*r,0)); b=np.digitize(ta,e)-1
    n=np.bincount(b,minlength=len(e)); prof.append((b,n,np.array([np.bincount(b,S[s][col][:,k],len(e)) for k in range(3)]).T))
  return prof
for col,nm in ((2,'count'),(3,'vol')):
  P=smooth_other(col); own=[];oth=[];al=[]
  for s in range(3):
    b=P[s][0]; f=S[s][col]
    own.append(f-(P[s][2]/np.maximum(P[s][1],1)[:,None])[b])
    o=[x for x in range(3) if x!=s]; oth.append(f-(sum(P[x][2] for x in o)/np.maximum(sum(P[x][1] for x in o),1)[:,None])[b])
    al.append(f-(sum(P[x][2] for x in range(3))/np.maximum(sum(P[x][1] for x in range(3)),1)[:,None])[b])
  show(nm+' minus own tau-mean',run(tube,fld=own)); show(nm+' minus other sprinklings tau-mean',run(tube,fld=oth)); show(nm+' minus all-3 tau-mean',run(tube,fld=al))
# tube t-bin mean removed
g=[]
for s in range(3):
  f=S[s][2].copy(); 
  t=S[s][0]; b=np.digitize(t,np.arange(0,T+.2,.2))
  num=sum(np.array([np.bincount(np.digitize(S[x][0],np.arange(0,T+.2,.2))[tube(*S[x][:2])],S[x][2][tube(*S[x][:2]),k],70) for k in range(3)]).T for x in range(3)); den=sum(np.bincount(np.digitize(S[x][0],np.arange(0,T+.2,.2))[tube(*S[x][:2])],minlength=70) for x in range(3))
  g.append(f-(num/np.maximum(den,1)[:,None])[b])
show('minus 3-sprinkling t-bin tube mean',run(tube,fld=g))
print('kurtosis & top-1% share of phi^2, K5,K7, windows')
for s in range(3):
  t,r,p,_v=S[s]; m=tube(t,r)
  for k in (1,2):
    print(s,'K5K7'[2*k-2:2*k],[(round(float(np.mean(x**4)/np.mean(x**2)**2),2),round(float(np.sort(x**2)[-max(1,len(x)//100):].sum()/np.sum(x**2)),3)) for a in W0 for x in [p[m&(t>=a)&(t<a+1.25),k]]])
