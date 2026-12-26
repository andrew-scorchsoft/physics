# Uses only raw Sloan measurements (angular radius, magnitude, star speed, redshift), never the published ratio.
import numpy as np, sys, re
D=sys.argv[1]; num=re.compile(r'^\s*[-+]?[\d.]+([eE][-+]?\d+)?\s*$'); n=lambda s: float(s) if num.match(s) else np.nan
def tsv(f):
    L=[l.rstrip('\n').split('\t') for l in open(f) if l.strip() and l[0]!='#']; h=L[0]
    A=np.array([[n(x) for x in q] for q in L[3:] if len(q)==len(h)]); return {k:A[:,i] for i,k in enumerate(h)}
cf=tsv(D+'/other/cf4.tsv'); six=tsv(D+'/other/sixdf.tsv'); print('6dF columns',list(six))
f=open(D+'/howlett/SDSS_PV_public.dat'); h=f.readline().strip('# \n').split(); S=np.array([[n(x) for x in l.split()] for l in f if l[0]!='#']); pv={k:S[:,i] for i,k in enumerate(h)}
i={int(p):q for q,p in enumerate(pv['PGC']) if p==p}
a,b=map(np.array,zip(*[(a,i[int(p)]) for a,p in enumerate(cf['PGC']) if p==p and int(p) in i and np.isfinite(cf['DMfp'][a])]))
th=np.log10(pv['deVRad_r'][b]*np.sqrt(pv['deVAB_r'][b])); z=pv['zcmb'][b]; m=pv['deVMag_r'][b]-pv['extinction_r'][b]; sb=m+5*th; s=np.log10(pv['SIGMA_STARS'][b])
listed=cf['DMfp'][a]; mz=5*np.log10(299792.458*z/75*(1+.775*z))+25; off=listed-mz
k=np.isfinite(th+z+sb+s+off)&(abs(off)<2)&(s>1.8); th,z,sb,s,off=[v[k] for v in(th,z,sb,s,off)]; print(k.sum())
lz=np.log10(z); one=np.ones_like(z)
A=np.c_[one,th,sb,s,lz,lz**2]
print('REGRESSION. true physics: size coefficient near -5, star speed near +6')
for nm,y in(('as listed',off),('sign flipped',-off)): print(nm,'size %.2f  star speed %.2f'%tuple(np.linalg.lstsq(A,y,rcond=None)[0][[1,3]]))
# no regression: in narrow boxes of redshift, star speed and surface brightness compare the biggest- and smallest-looking thirds
R=[]
box=np.c_[np.floor(z/.004),np.floor(s/.04),np.floor(sb/.25)]; u,inv=np.unique(box,axis=0,return_inverse=True); inv=inv.ravel(); o=np.argsort(inv); 
for g in np.split(o,np.cumsum(np.bincount(inv))[:-1]):
    if len(g)<9: continue
    g=g[np.argsort(th[g])]; t=len(g)//3; R.append((off[g[-t:]].mean()-off[g[:t]].mean(),th[g[-t:]].mean()-th[g[:t]].mean()))
R=np.array(R); print('BOXES',len(R),'galaxies that look',f'{10**R[:,1].mean():.2f}x bigger are listed {R[:,0].mean():+.3f} +- {R[:,0].std()/len(R)**.5:.3f} mag farther(+)/nearer(-); expected about {-5*R[:,1].mean():+.2f}; boxes with the wrong direction {np.mean(R[:,0]>0):.2f}')
