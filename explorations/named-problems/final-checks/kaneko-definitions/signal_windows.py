"""How far the late rise in Kaneko's median signal depends on the last window. Same published file as their_data.py, median and binning
rewritten. usage: python3 -I signal_windows.py FILE"""
import sys,io,zipfile,pickle,numpy as np
OK={"_reconstruct","ndarray","dtype","_frombuffer","scalar"}
class U(pickle.Unpickler):
    def find_class(self,m,n):
        if m.split(".")[0]=="numpy" and n in OK: return super().find_class(m,n)
        raise pickle.UnpicklingError((m,n))
def rd(b):
    f=io.BytesIO(b); v=np.lib.format.read_magic(f); sh,fo,dt=(np.lib.format.read_array_header_1_0 if v==(1,0) else np.lib.format.read_array_header_2_0)(f)
    return U(f).load() if dt.hasobject else np.frombuffer(f.read(),dt).reshape(sh)
z=zipfile.ZipFile(sys.argv[1]); d={n[:-4]:rd(z.read(n)) for n in z.namelist()}
T=float(d["T"]); S=len(d["t"]); e=np.arange(0,T+1e-9,.2); mid=(e[:-1]+e[1:])/2; w=np.arange(2.5,T-.5-1.2,1.25); tc=w+.625
fit=lambda y,n=0: np.polyfit(tc[-n:],np.log(y[-n:]),1)[0]
# median signal rewritten with a separate binning, windows and leave-outs varied
rng=np.random.default_rng(1)
def run(var,k,db=.2,rad=(.4,.3),pick=None,off=0.):
    e=np.arange(off,T+1e-9,db); mid=(e[:-1]+e[1:])/2; M=np.full((S,len(mid)),np.nan); n=np.zeros((S,len(w)))
    for s in range(S):
        t=np.asarray(d["t"][s],float); r=np.asarray(d["r"][s],float); p=np.asarray(d[var][s],float)[:,k]
        tube=r<rad[0]*np.minimum(t,T-t)+rad[1]
        for j in range(len(mid)):
            q=p[tube&(t>=e[j])&(t<e[j+1])]
            if len(q)>=2: M[s,j]=np.sort(q)[[(len(q)-1)//2,len(q)//2]].mean()
        n[s]=[((t>=a)&(t<a+1.25)&tube).sum() for a in w]
    f=lambda idx:np.array([np.sqrt(np.nanmean(np.nanmean(M[idx],0)[(mid>=a)&(mid<a+1.25)]**2)) for a in w])
    return f,n
def sl(y,a,b): return np.polyfit(tc[a:b],np.log(y[a:b]),1)[0]
print("T",T,"windows",np.round(w,2),"sprinklings",S)
for var in ("pn","pv"):
  for k,nm in ((1,"K5"),(2,"K7")):
    f,n=run(var,k); y=f(list(range(S)))
    print(var,nm,"signal by window",np.round(y,4),"elements/window",n.mean(0).round())
    print("   all 7 %+.3f | last 4 %+.3f | windows 4-6 %+.3f | last 3 %+.3f | 1-6 %+.3f"%(sl(y,0,7),sl(y,3,7),sl(y,3,6),sl(y,4,7),sl(y,0,6)))
    print("   each sprinkling, last 4:",*["%+.3f"%sl(f([s]),3,7) for s in range(S)],"| 4-6:",*["%+.3f"%sl(f([s]),3,6) for s in range(S)])
    print("   leave one sprinkling out, last 4:",*["%+.3f"%sl(f([a for a in range(S) if a!=s]),3,7) for s in range(S)],"| 4-6:",*["%+.3f"%sl(f([a for a in range(S) if a!=s]),3,6) for s in range(S)])
    print("   other bins/tubes, last 4 | 4-6:",*["%+.2f|%+.2f"%(sl(g,3,7),sl(g,3,6)) for g in [run(var,k,db=b,rad=r)[0](list(range(S))) for b,r in ((.1,(.4,.3)),(.3125,(.4,.3)),(.2,(.3,.3)),(.2,(.5,.3)),(.2,(0,.8)))]])
