import numpy as np,glob
A=np.nan_to_num(np.load('ais_paths.npy')); n=A.shape[1]   # 14 seeds from litmc.py
ph=[(1,1),(1,-1j),(1,1j),(1,-1),(-1,1j),(-1,-1j),(-1,1)]
w=abs(A[0]); print('14 seeds, paths',n,'ESS',w.sum()**2/(w**2).sum())
rng=np.random.default_rng(0); idx=rng.integers(0,n,(2000,n))
for p,a in zip(ph,A):
    b=a[idx].mean(1); r=b/A[0][idx].mean(1); print(p,'X=',a.mean().round(3),'+-',b.real.std().round(3),b.imag.std().round(3),' ratio to (1,1)',(a.mean()/A[0].mean()).round(3),'+-',r.real.std().round(3),r.imag.std().round(3))
