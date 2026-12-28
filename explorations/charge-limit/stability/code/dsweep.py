# sweep over stored disc solutions: m=0,1,2 static sign relative to AdS, eigenvalues nearest 0, dQ/domega; optional G scan
from dop import *
ms=[int(x) for x in sys.argv[2].split(',')]; Gs=[float(x) for x in sys.argv[3].split(',')] if len(sys.argv)>3 else []; out=open('dsweep.jl','a')
for f in sys.argv[1].split(','):
    t=time.time(); f=f if f.endswith('.npz') else f+'.npz'; P,u,a,q2=load(f); o=DOp(P,u,q2,a); z=ads(P,q2); z.keep=False; r=dict(f=f,a=round(a,5),rq=round(float(np.sqrt(q2)/P.Dl),5),De=P.Dl,phi=round(float(np.abs(o.phi).max()),4),lapse=float('%.3g'%np.sqrt(-o.B['g'][0,0]*o.z**2).min()),grid=[P.nR,P.nc])
    for m in ms:
        l,s,V=o.low(m,vec=True); o.fac=None; r['odd%d'%m]=[(complex(np.round(l[k],3)),'peak row %d of %d'%(np.abs(V[:,k].reshape(P.nR-1,-1)).max(1).argmax(),P.nR-1)) for k in range(len(l)) if l[k].real<.2]; z.factor(m,'even'); r['s%d'%m]=s*z.sign; r['m%d'%m]=[complex(round(x.real,4),round(x.imag,4)) if abs(x.imag)>1e-6 else round(float(x.real),4) for x in l]
        if m==0: r['dQdw']=round(o.resp(),4)
        if Gs:
            g=[]
            o.keep=False
            for G in Gs: o.factor(m,'all',G); x=o.sign; z.factor(m,'all',G); g.append(x*z.sign)
            r['G%d'%m]=g; o.keep=True
    r['t']=round(time.time()-t); out.write(json.dumps(r,default=str)+'\n'); out.flush(); print(r,flush=True)
