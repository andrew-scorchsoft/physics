"""Turns the public posterior samples into -2 ln(likelihood) tables on a (M,R) grid, so skew and correlation are kept. Radius priors in those papers are flat (or flat in
compactness at nearly fixed mass); the radio mass prior is kept because it is data. usage: likelihoods.py folder_of_downloads out.npz"""
import sys,glob,gzip,numpy as np
from scipy.ndimage import gaussian_filter
D=sys.argv[1]; Mg=np.arange(.9,3.2,.01); Rg=np.arange(6,20,.05); out=dict(Mg=Mg,Rg=Rg)
def one(g): return glob.glob(D+'/'+g)[0]
def two(f,rm=False,**k):
    a=np.loadtxt(f,**k); m,r=(a[:,1],a[:,0]) if rm else (a[:,0],a[:,1]); return m,r,(a[:,2] if a.shape[1]>2 else np.ones(len(m)))
src={'J0740 Salmi24':two(one('j0740/*/*equal_weights.dat')),'J0740 Dittmann24':two(D+'/j0740d.txt',True),'J0437 Choudhury24':two(one('j0437c/*/samples/*equal_weights.dat')),
 'J0437 Stammler26':two(one('j0437s/*/*.dat')),'J0437 Miller26':two(D+'/j0437m.txt',True),'J0614 Mauviard25':two(one('j0614/*/samples/*')),'J0614 Miller26':two(D+'/j0614m.txt',True),
 'J0030 Kini26':two(D+'/j0030.txt'),'J1614 Mauviard26':two(one('j1614/*equal_weights'))}
def wq(x,w,q): i=np.argsort(x); c=np.cumsum(w[i])/w.sum(); return [x[i][np.searchsorted(c,a)] for a in q]
for n,(m,r,w) in src.items():
    ok=(w>0); m,r,w=m[ok],r[ok],w[ok]; neff=w.sum()**2/(w**2).sum()
    h=np.histogram2d(m,r,bins=[np.append(Mg-.005,Mg[-1]+.005),np.append(Rg-.025,Rg[-1]+.025)],weights=w)[0]
    sm,sr=np.diff(wq(m,w,(.16,.84)))[0]/2,np.diff(wq(r,w,(.16,.84)))[0]/2
    a=gaussian_filter(h,(.18*sm/.01,.18*sr/.05)); b=gaussian_filter(h,(.6*sm/.01,.6*sr/.05)); f=a/a.max()+1e-3*b/b.max(); f/=f.max()
    out[n]=-2*np.log(np.maximum(f,1e-14)); print('%-18s n_eff %7d  M %s  R %s  best (M,R)=(%.2f,%.2f)'%(n,neff,np.round(wq(m,w,(.16,.5,.84)),3),np.round(wq(r,w,(.023,.16,.5,.84,.977)),2),Mg[np.unravel_index(f.argmax(),f.shape)[0]],Rg[np.unravel_index(f.argmax(),f.shape)[1]]),'P(C>0.2707) %.3f P(C>0.3126) %.4f'%tuple(w[1.476625*m/r>x].sum()/w.sum() for x in(.270734,.312583)))
def sn(m,ml,mh,r,rl,rh):
    a,b=Mg[:,None]-m,Rg[None]-r; return np.where(a<0,a/ml,a/mh)**2+np.where(b<0,b/rl,b/rh)**2
# split normals from the papers' own tables: for Qi we found no samples, the rest are there for comparison
out['sn J0437M']=sn(1.431,.043,.043,13.892,2.069,1.250); out['J0437 Miller, symmetric']=sn(1.418,.044,.044,13.45,1.65,1.65); out['J0437 Qi26']=sn(1.38,.03,.03,13.25,.35,.34)
out['J0437 Qi26 NICER only']=sn(1.48,.02,.02,10.72,.57,.58)
for n,v in {'sn J0740':(2.073,.069,.069,12.49,.88,1.28),'sn J0437S':(1.377,.034,.038,11.35,.39,.40),'sn J0437C':(1.418,.037,.037,11.36,.63,.95),'sn J0614X':(1.44,.07,.06,10.29,.86,1.01),'sn J0030':(1.43,.17,.20,12.68,1.04,1.31),
 'sn J0030 Riley19':(1.34,.16,.15,12.71,1.19,1.14)}.items(): out[n]=sn(*v)
# GW170817: posterior over prior in the binary tide, sampling prior flat in each star's tide
lt=lambda m1,m2,a,b:16/13*((m1+12*m2)*m1**4*a+(m2+12*m1)*m2**4*b)/(m1+m2)**5; X=np.arange(0,3001,10.); out['Lg']=X
for n in('low','high'):
    a=np.genfromtxt(gzip.open(D+'/gw_%s.gz'%n),names=True); m1,m2=a['m1_detector_frame_Msun'],a['m2_detector_frame_Msun']; L=lt(m1,m2,a['lambda1'],a['lambda2']); g=np.random.default_rng(3); q=[lt(m1,m2,*g.uniform(0,5000,(2,len(m1)))) for _ in range(80)]; q=np.concatenate(q)
    s=40.; k=lambda x:np.array([(np.exp(-.5*((v-x)/s)**2)+np.exp(-.5*((v+x)/s)**2)).mean() for v in X]); f=k(L)/k(q); f/=f[X<1500].max(); out['gw_'+n]=-2*np.log(np.maximum(f,1e-6)); print('GW170817',n,len(L),'peak',X[f[X<1500].argmax()],'-2lnL at 200,300,400,500,600,700:',np.round(np.interp([200,300,400,500,600,700],X,out['gw_'+n]),2),'90%% range printed 70-720 / <630')
np.savez_compressed(sys.argv[2],**out)
