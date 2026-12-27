"""Growth of |phi| on single sprinklings against (i) the averaged Green function and (ii) the density-noise theory."""
import numpy as np, sys, glob, collections
from noise import wn; from green import *
def load(files):
    d=collections.defaultdict(lambda:collections.defaultdict(list))
    for fn in files:
        for l in open(fn):
            if l[0]=="#": continue
            nm,t,c,m,r,lg=l.split(); d[nm][float(t)].append((int(c),float(m),float(r),float(lg)))
    return d
if __name__=="__main__":
    D=int(sys.argv[1]); files=sorted(glob.glob(sys.argv[2])); d=load(files); T=float(open(files[0]).readline().split("T")[1].split()[0]); print(len(files),"sprinklings, T =",T)
    if D==4:
        O={"L3":(data(3,{}),-25.384+3.795j),"L5":(data(5,{4:230,5:-80}),None)}; R={k:wn(*v[0],v[1])[1] for k,v in O.items()}
    print("growth rates per discreteness length, fit over tau in [T/3,0.8T]; mean+-sd over sprinklings")
    print("%-9s %18s %18s %10s %10s"%("op","rms","typical (ln|phi|)","noise thy","mean-op"))
    for nm in sorted(d,key=lambda s:(s[2],-float(s.split("_")[1]),s)):
        k,e=nm.split("_"); e=float(e); ts=[t for t in sorted(d[nm]) if T/3<t<.8*T and len(d[nm][t])==len(files)]
        a=np.array([[ [q[2],q[3]] for q in d[nm][t]] for t in ts]); s1=[np.polyfit(ts,np.log(a[:,j,0]),1)[0] for j in range(len(files))]; s2=[np.polyfit(ts,a[:,j,1],1)[0] for j in range(len(files))]
        if D==4: th=R[k[:2]](e)/2*e**.25; mo=.3756*e**.25 if k[:2]=="L3" else 0
        else: th=np.sqrt(e/2)*e**.5; mo=0
        print("%-9s %8.4f +- %6.4f %8.4f +- %6.4f %10.4f %10.4f"%(nm,np.mean(s1),np.std(s1),np.mean(s2),np.std(s2),th,mo))
