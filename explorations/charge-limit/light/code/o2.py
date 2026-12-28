from light import *; import glob
def o2(f):
    b=Br.load(f,'x'); g=b.g; v=(g.Dz[0]@b.U[...,6].T); 
    with np.errstate(all='ignore'): O=v/g.R**2
    R=g.R[2:9]; p=np.polyfit(R**2,O[2:9],2); return b.a,g.q/g.De,p[-1],O[2:6]
for k in (5,6,7,9,10,11): print(o2('sol/w100_k%03d.pkl'%k))
