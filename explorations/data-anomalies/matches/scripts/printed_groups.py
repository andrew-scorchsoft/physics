"""Does the sign fault appear in the paper's own printed table, or only in the VizieR copy? First dataset only."""
import os, sys, numpy as np
D=os.environ['GALDATA']; C=299792.458
P=[(44715,34.964),(56962,36.065),(58265,35.510),(36071,37.006),(55151,37.393),(47202,36.391),(45753,37.443),(51335,37.415),(47982,37.240),(42543,37.436)]  # 1PGC, printed group FP modulus, arXiv:2209.11238 Table 3
L=[l.rstrip('\n').split('\t') for l in open(D+'/other/cf4.tsv')]; h=L[[i for i,l in enumerate(L) if l[0]=='PGC'][0]]
num=lambda x: float(x) if x.strip() else np.nan
R=[l for l in L if l[0].strip().isdigit()]; col=lambda n: np.array([num(l[h.index(n)]) for l in R])
pgc,grp,v,fp,efp=[col(n) for n in ('PGC','1PGC','Vcmb','DMfp','e_DMfp')]
f=open(D+'/howlett/SDSS_PV_public.dat'); N=f.readline().strip('# \n').split(); T=np.genfromtxt(D+'/howlett/SDSS_PV_public.dat',dtype=str)
g=lambda n:T[:,N.index(n)].astype(float); eta=dict(zip(g('PGC').astype(int),g('logdist_corr'))); zc=dict(zip(g('PGC').astype(int),g('zcmb')))
zz=np.linspace(0,.25,5001);E=np.sqrt(.31*(1+zz)**3+.69);dc=np.r_[0,np.cumsum(.5*(1/E[1:]+1/E[:-1])*np.diff(zz))]*C/75
dm=lambda z:5*np.log10(np.interp(z,zz,dc)*(1+z)*1e5)
G={int(l[0]):num(l[2]) for l in (x.rstrip('\n').split('\t') for x in open(D+'/other/cf4g.tsv')) if l[0].strip().isdigit()}
print('group  n_fp n_sdss printed_FP  VizieR_members_mean  if +5(flipped)  if -5(right)'); a=[]
for q,p in P:
    k=(grp==q)&np.isfinite(fp); w=efp[k]**-2; s=[int(x) for x in pgc[k] if int(x) in eta]
    e=np.array([eta[x] for x in s]); d=np.array([dm(zc[x]) for x in s]); we=np.array([efp[k][list(pgc[k]).index(x)] for x in s])**-2.
    if len(s)<20: print(q,k.sum(),len(s),p,'mostly not SDSS'); continue
    pl,mi=np.average(d+5*e,weights=we),np.average(d-5*e,weights=we); a.append((p-pl,p-mi,np.average(e,weights=we)))
    print(q,k.sum(),len(s),p,round(np.average(fp[k],weights=w),3),round(pl,3),round(mi,3),'mean ratio',round(a[-1][2],4))
a=np.array(a); print('scatter of printed minus +5 version:',a[:,0].std(ddof=1).round(4),' minus -5 version:',a[:,1].std(ddof=1).round(4),' mean ratio spread',a[:,2].std(ddof=1).round(4)); print(a.round(3))
