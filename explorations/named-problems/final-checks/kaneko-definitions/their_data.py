"""Kaneko's published raw run (zenodo.23091783, paper_code.zip, data/win/retard_3000_0.03_16.npz): eps = 0.03, n_k = 3000.
Repeats their own signal, then the rms of single elements in the same tube. The file holds pickled arrays, so it's read with an
unpickler that only allows numpy arrays. usage: python3 -I their_data.py FILE"""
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
for var,lab in (("pn","counts"),("pv","volumes")):
    for k,nm in ((1,"K5"),(2,"K7")):
        M=np.full((S,len(mid)),np.nan); el=[]
        for s in range(S):
            t=np.asarray(d["t"][s],float); r=np.asarray(d["r"][s],float); p=np.asarray(d[var][s],float)[:,k]; tube=r<.4*np.minimum(t,T-t)+.3; i=np.digitize(t,e)-1
            for j in range(len(mid)):
                m=tube&(i==j)
                if m.sum()>=2: M[s,j]=np.median(p[m])
            el.append([np.sqrt((p[tube&(t>=a)&(t<a+1.25)]**2).mean()) for a in w])
        sig=np.nanmean(M,0); y=np.array([np.sqrt(np.nanmean(sig[(mid>=a)&(mid<a+1.25)]**2)) for a in w])
        print(nm,lab,"their signal %+.3f"%fit(y)," | single-element rms, last 4 windows, each sprinkling:"," ".join("%+.3f"%fit(np.array(x),4) for x in el)," all windows:"," ".join("%+.3f"%fit(np.array(x)) for x in el))
        print("   signal, last 4 windows: %+.3f" % fit(y,4))
        print("   element rms by window, mean of 3:"," ".join("%.3f"%x for x in np.mean(el,0)))
