# Run fetch.sh first (it fills ./d). Forecast only: it never averages or prints a velocity.
# composition only: which stellar ages do central and other galaxies have? No mean velocity is computed or printed.
import numpy as np,glob
from scipy.spatial import cKDTree
g=np.vstack([np.genfromtxt(f,delimiter=',',skip_header=2) for f in glob.glob('d/s_*.csv')])
g=g[np.isfinite(g).all(1)]; g=g[(g[:,4]>0.8)&(g[:,4]<2.6)]
ed=np.array([1.0,1.4,1.6,1.8,1.9,2.1])
Ma=np.array([-0.39,1.61,5.09,9.17,14.75]); De=np.array([-0.5,0.0,6.0,9.9,10.6])
mid=np.array([1.25,1.5,1.7,1.85,1.98])
b=np.clip(np.digitize(g[:,4],ed)-1,0,4)
rows=[l.split('\t') for l in open('d/gmbcg.tsv') if l[:1] not in '#\n'][3:]
B=[]
for r in rows:
    try: ra,de,z=float(r[3]),float(r[4]),float(r[7])
    except: continue
    if 0.1<z<0.4: B.append((ra,de,z))
B=np.array(B); print('BCGs with catalogue spec z',len(B))
def xyz(ra,de): ra,de=np.radians(ra),np.radians(de); return np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]
X=xyz(g[:,0],g[:,1]);T=cKDTree(X);XB=xyz(B[:,0],B[:,1])
d,i=T.query(XB,distance_upper_bound=np.radians(2/3600)); ok=np.isfinite(d); B,XB,i=B[ok],XB[ok],i[ok]
sel=abs(g[i,2]-B[:,2])<0.01; B,XB,i=B[sel],XB[sel],i[sel]; print('matched to old-Sloan D4000',len(B))
zz=np.linspace(0,.5,2001);DA=np.concatenate([[0],np.cumsum(299792.458/70/np.sqrt(.3*(1+(zz[1:]+zz[:-1])/2)**3+.7)*np.diff(zz))])/(1+zz)
da=np.interp(B[:,2],zz,DA)
print('BCG D4000 fractions',np.bincount(b[i],minlength=5)/len(i),'median vdisp',np.median(g[i,3]))
out=[]
for k,(q,c) in enumerate(zip(XB,B)):
    n=np.array(T.query_ball_point(q,6/da[k])); n=n[n!=i[k]]
    if len(n)==0: continue
    dv=299792.458*(g[n,2]-g[i[k],2])/(1+g[i[k],2]); m=abs(dv)<1500; n=n[m]   # within ~2 sigma, sign discarded
    if len(n)<4: continue
    R=2*np.arcsin(np.linalg.norm(X[n]-q,axis=1)/2)*da[k]
    out.append(np.c_[R,b[n],np.full(len(n),b[i[k]]),np.full(len(n),k),np.full(len(n),c[2])])
o=np.vstack(out); print('clusters',len(out),'pairs',len(o),'mean z',np.mean([x[0,4] for x in out]),'per pair',o[:,4].mean())
for lo,hi in [(0,1.1),(1.1,2.1),(2.1,4.4),(4.4,6),(0,6)]:
    s=(o[:,0]>=lo)&(o[:,0]<hi); f=np.bincount(o[s,1].astype(int),minlength=5)/s.sum()
    r=[ (C[o[s,1].astype(int)]-C[o[s,2].astype(int)]).mean() for C in (Ma,De)]
    print(lo,hi,s.sum(),np.round(f,3),'shift in member-minus-BCG after correction (MaNGA,DESI): %.1f %.1f'%tuple(r))

# same again, letting the MaNGA correction grow with star speed
v=g[:,3]
def del_ma(n):
    r=Ma[b[n]].copy(); m=(b[n]>=3)&(v[n]>70); r[m]=np.interp(v[n][m],[110,175,225,325],[8.8,11.0,14.1,20.6]); return r
tot=[];K=[]
for kk,(q,c) in enumerate(zip(XB,B)):
    n=np.array(T.query_ball_point(q,6/da[kk])); n=n[n!=i[kk]]
    if len(n)<4: continue
    dv=299792.458*(g[n,2]-g[i[kk],2])/(1+g[i[kk],2]); n=n[abs(dv)<1500]
    if len(n)<4: continue
    tot.append((del_ma(n)-del_ma(np.array([i[kk]]))[0]).sum()); K.append(len(n))
print('MaNGA correction with star speed: %.1f'%(sum(tot)/sum(K)))
print('effective number of BCGs', sum(K)**2/sum(np.array(K)**2.), len(K))
print('BCG mean correction MaNGA',del_ma(i).mean(),'flat MaNGA',Ma[b[i]].mean(),'DESI',De[b[i]].mean())
