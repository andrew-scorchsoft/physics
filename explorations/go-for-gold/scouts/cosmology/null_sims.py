import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np, nec_fit as N, nec_sn as S
nec=lambda st=None:min((S.nec(lambda f,b,m,sn:N.resid(f,b,m,None),s) for s in [st,None,np.r_[np.linspace(.25,.6,N.nb),.0224,.14]]),key=lambda x:x[0])
b=nec(); print('NNLS check of BAO+CMB NEC optimum',2*b[0])
w=N.fit('w0wa',None); p=w[1]; r,_=N.resid(p[:-2],p[-2],p[-1],None); yb0=N.yb.copy(); yc0=N.yc.copy(); C0=N.Cb.copy()
tb=yb0+np.linalg.inv(N.Lb)@r[:13]; tc=yc0+np.linalg.inv(N.Lc)@r[13:16]
for s in (1,.7,.5):
    N.Lb=np.linalg.inv(np.linalg.cholesky(C0*s)); N.yb,N.yc=tb,tc; print('noise-free, BAO cov x%.1f: NEC chi2 %.2f'%(s,2*nec()[0]))
N.Lb=np.linalg.inv(np.linalg.cholesky(C0)); 
# null distribution: truth = NEC optimum for real data; simulate BAO+CMB, compare w0wa with NEC class
q=b[1]; r,_=N.resid(q[:-2],q[-2],q[-1],None); mb=yb0+np.linalg.inv(N.Lb)@r[:13]; mc=yc0+np.linalg.inv(N.Lc)@r[13:16]
rng=np.random.default_rng(1); out=[]
import time; t=time.time()
while time.time()-t<70:
    N.yb=mb+np.linalg.cholesky(C0)@rng.normal(size=13); N.yc=mc+np.linalg.cholesky(N.Cc)@rng.normal(size=3)
    try: out.append(2*nec()[0]-2*N.fit('w0wa',None)[0])
    except Exception as e: pass
o=np.array(out); print(len(o),'sims; NEC-w0wa quantiles',np.quantile(o,[.05,.5,.84,.95,.99]).round(2),'P(>=7.36)=',(o>=7.36).mean())
