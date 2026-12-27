"""unit element at origin, diamond geometry: rms and median |phi| against proper time from the source; also smooth bump source."""
import numpy as np, glob, sys
fs=sorted(glob.glob(sys.argv[1])); L=[]
for fn in fs:
    a=np.fromfile(fn); N,no=int(a[0]),int(a[1]); p=a[3:3+4*N].reshape(N,4); L.append((np.sqrt(np.maximum(p[:,0]**2-(p[:,1:]**2).sum(1),0)),p,a[3+4*N:].reshape(N,no))); T=a[2]
print(len(fs),"files, N~",len(L[0][1]),"T",T)
w=float(sys.argv[2])
for g,nm in enumerate(["L5 count, unit element","L5 volume, unit element","L5 count, smooth bump width lk","BD count, unit element"]):
    for i,e in enumerate((1,.3,.1,.03)):
        R=[]
        for lo in np.arange(w,T-w/2,w):
            d=[ph[(t>=lo)&(t<lo+w),4*g+i] for t,p,ph in L]; per=[np.sqrt(np.mean(x**2)) for x in d if len(x)>10]; d=np.concatenate(d)
            if len(d)<50: continue
            sq=np.sort(d*d)[::-1]; R.append((lo+w/2,np.sqrt(d.dot(d)/len(d)),np.median(abs(d)),d.mean(),sq[:max(1,len(sq)//100)].sum()/sq.sum(),np.exp(np.mean(np.log(per)))))
        R=np.array(R); k=R[:,0]>=.5*R[-1,0]
        f=lambda c:np.polyfit(R[k,0],np.log(R[k,c]),1)[0]
        print("%s eps=%g  rate/l: rms %.3f, median %.3f, typical(seed geo-mean) %.3f"%(nm,e,f(1),f(2),f(5)))
        print("    tau: rms/median/top1%share  "+"  ".join("%.0f:%.2g/%.2g/%.2f"%(r[0],r[1],r[2],r[4]) for r in R[::max(1,len(R)//7)]))
