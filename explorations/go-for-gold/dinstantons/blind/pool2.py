from ais import *
import glob
fs=sorted(glob.glob('aout_2_1200_*.pt')); D=[torch.load(f) for f in fs]
a=torch.cat([d[0] for d in D]);ph=torch.cat([d[1] for d in D]).real;B=torch.cat([d[2] for d in D]); m=Model(2)
v=(a-ref(2)).exp()*ph; print(len(v),"X_2 = %.3f +- %.3f"%(v.mean(),v.std()/len(v)**.5),"min phase %.2f mean %.3f"%(ph.min(),v.sum()/v.abs().sum()))
_,_,w=m.split(B); W=torch.einsum('xai,cab,xbi->xc',w.conj(),tau,w).real; W2=(W**2).sum(1)
for n,x,e in (("|TrW|^2",W2,48),("|TrW|^4",W2**2,3840),("S_B",m.bos(B),20)):
    r=(v*x).sum()/v.sum(); er=((v*(x-r))**2).sum().sqrt()/v.sum(); print(n,"%.2f +- %.2f expected %d"%(r,er,e))
