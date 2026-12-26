# Is DESI Figure 15 (arXiv 2512.03226) as narrow as "same sign" predicts, or as wide as "opposite sign" predicts?
# Usage: python3 -I desi_figure.py DATA_DIR DESI_vs_CF4_dm.png   (the PNG is in the arXiv source)
import numpy as np, sys, re
from PIL import Image
D=sys.argv[1]; im=np.array(Image.open(sys.argv[2]).convert('RGB')).astype(int); R,G,B=im[...,0],im[...,1],im[...,2]
blue=(B>150)&(B-R>60)&(G>90)&(G<200)&(R<175)
x0,x1=405.,4125.; r0,rm,r1=2187.,2525.,2863.
def tsv(f):
    L=[l.rstrip('\n').split('\t') for l in open(f) if l.strip() and l[0]!='#']; h=L[0]; n=lambda s: float(s) if re.match(r'^\s*[-+]?[\d.]+\s*$',s) else np.nan
    A=np.array([[n(x) for x in q] for q in L[3:] if len(q)==len(h)]); return {k:A[:,i] for i,k in enumerate(h)}
cf=tsv(D+'/other/cf4.tsv')
f=open(D+'/howlett/SDSS_PV_public.dat'); h=f.readline().strip('# \n').split(); S=np.array([[float(x) if re.match(r'^[-+\d.eE]+$',x) else np.nan for x in l.split()] for l in f if l[0]!='#']); pv={k:S[:,i] for i,k in enumerate(h)}
i={int(p):q for q,p in enumerate(pv['PGC']) if p==p}
ab=[(a,i[int(p)]) for a,p in enumerate(cf['PGC']) if p==p and int(p) in i and np.isfinite(cf['DMfp'][a])]; a,b=map(np.array,zip(*ab))
e=pv['logdist_corr'][b]; listed=cf['DM'][a]; mz=listed-5*e; rng=np.random.default_rng(3)
q=rng.choice(len(a),12800,replace=False); e=e[q]; listed=listed[q]; mz=mz[q]
# picture scale: residual panel is (r1-r0) px for 5 mag; dot radius ~8 px
rad=8; yy,xx=np.mgrid[-rad:rad+1,-rad:rad+1]; disc=np.argwhere(yy**2+xx**2<=rad*rad)-rad
def render(x,y):
    M=np.zeros(im.shape[:2],bool); px=(x0+(x-30)/10*(x1-x0)).round().astype(int); py=(rm-y/5*(r1-r0)).round().astype(int)
    for dy,dx in disc:
        u,v=py+dy,px+dx; k=(u>r0)&(u<r1)&(v>x0)&(v<x1); M[u[k],v[k]]=1
    return M
bands=[(.5,.75),(.75,1),(1,1.25),(1.25,1.5),(1.5,2)]
def cover(M):
    o=[]
    for lo,hi in bands:
        for s in(1,-1):
            p=sorted((rm-s*lo/5*(r1-r0),rm-s*hi/5*(r1-r0))); o.append(M[int(p[0]):int(p[1]),int(x0+.55*(x1-x0)):int(x0+.85*(x1-x0))].mean())
    return np.round(o,3)
print('bands',bands,'(above, below)'); print('figure            ',cover(blue))
for c in (.95,.9,.8,.6,0):   # how alike two independent Fundamental Plane ratios for one galaxy are
    n=rng.normal(0,e.std()*np.sqrt(1-c*c),len(e)); eD=c*e+n
    for nm,mD in (('listed sign ',mz+5*eD),('opposite sign',mz-5*eD)):
        res=listed-mD; print(nm,'corr',c,'rms %.2f'%res.std(),cover(render(listed,res-res.mean())))
