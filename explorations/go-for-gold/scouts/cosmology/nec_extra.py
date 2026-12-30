"""Follow-ups on BAO+CMB only: noise-free test, drivers, early-universe escape. python nec_extra.py DATA_DIR"""
import numpy as np, nec_fit as N
g=lambda k,**kw:2*N.fit(k,None,**kw)[0]
base={k:N.fit(k,None,starts=5) for k in('LCDM','w0wa','NEC')}
print('base',{k:round(2*v[0],3) for k,v in base.items()})
b=N.fit('NEC',None,starts=12,seed=3); print('12 more starts',2*b[0])
# 1. noise-free: pretend w0wa best fit is the truth
yb0,yc0=N.yb.copy(),N.yc.copy(); p=base['w0wa'][1]; r,_=N.resid(p[:-2],p[-2],p[-1],None)
N.yb=yb0+np.linalg.inv(N.Lb)@r[:13]; N.yc=yc0+np.linalg.inv(N.Lc)@r[13:16]
a=N.fit('NEC',None,starts=5); print('noise-free w0wa truth: chi2 LCDM',round(g('LCDM'),2),' NEC',round(2*a[0],2))
rr=a[2]; y=np.r_[N.Lb.T@rr[:13],N.Lc.T@rr[13:]]/np.sqrt(2*a[0])   # certificate direction (raw data units)
print('direction (per 1 sigma of each datum):'); 
for i in range(13): print('  z=%.3f %s %+.2f'%(N.zb[i],N.tb[i],y[i]*np.sqrt(N.Cb[i,i])))
for i,n in enumerate(['theta*','wb','wbc']): print('  ',n,'%+.2f'%(y[13+i]*np.sqrt(N.Cc[i,i])))
N.yb,N.yc=yb0,yc0
# 2. leave one redshift out: blow up its errors
C0=N.Cb.copy()
for z in sorted(set(N.zb)):
    C=C0.copy(); k=N.zb==z; C[np.ix_(k,k)]*=1e6; N.Lb=np.linalg.inv(np.linalg.cholesky(C)); q=[g(k_) for k_ in('LCDM','w0wa','NEC')]
    print('drop z=%.3f: w0wa-LCDM %.2f  NEC-LCDM %.2f'%(z,q[1]-q[0],q[2]-q[0]))
N.Lb=np.linalg.inv(np.linalg.cholesky(C0))
# 3. early-universe escape: common shift of both rulers, or shift of early matter density centre
E00=N.E0.copy()
for s in (0,-.004,-.008,-.012,-.016,-.02): 
    N.E0=E00+np.array([0,s,s]); print('rulers x(1%+.3f): LCDM %.2f NEC %.2f'%(s,g('LCDM'),g('NEC')))
N.E0=E00
for s in (0,-.5,-1,-1.5,-2,-3):
    N.yc=yc0+np.array([0,0,s*N.Cc[2,2]**.5]); print('CMB wbc shifted %+.1f sigma: LCDM %.2f NEC %.2f w0wa %.2f'%(s,g('LCDM'),g('NEC'),g('w0wa')))
