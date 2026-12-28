from r3 import *
D=1.5+np.sqrt(102.25);m2=D*(D-3);q=13.
for f0 in np.arange(.15,.271,.02):
    bs=np.arange(np.sqrt(m2)*.9,np.sqrt(m2)+6,.15); print('%.3f'%f0,'%.2f'%bs[0],''.join(cls(f0,b,q,m2) for b in bs),flush=True)
