from hv import *
import glob
N=int(sys.argv[1]); dl=float(sys.argv[2]); kw=eval(sys.argv[3])
G0=None; START=glob.glob(sys.argv[4])[0];  fo=open(f'small_N{N}.txt','a')
for R in map(float,sys.argv[5:]):
    t=time.time(); p=auto(R,N); l1=-np.log(R)+2.; p.update(ka=int(np.ceil(l1/dl))); p.update(kw)
    if G0 is None: G0,q0,a0,z0=load(START); hist=[]
    G=build(**p); q={nm:evalpts(G0,q0,e) for nm,e in G.els.items()}
    # throat fields live at s - ln R : shift the old solution accordingly
    G1,s=G0,np.log(R/G0.R)
    class E: pass
    for nm in G.names:
        if nm[0] in 'TAN':
            e=G.els[nm]; f=E(); f.ref=E(); f.kind='L'; f.n=e.n; th=1/(1+np.exp(1.5*(e.Y1+2.2))); s_=e.Y1-s*th; f.Y1=s_; f.Y2=e.Y2; f.ref.Z=e.ref.Z; q[nm]=evalpts(G0,q0,f)
    if len(hist)>1: (r1,a1,z1),(r2,a2,z2)=hist[-2:]; f=(R-r2)/(r2-r1); a0,z0=a2+f*(a2-a1),z2+f*(z2-z1)
    q,a,zh,ok=newton(G,q,a0,z0,verbose=0,maxit=20,cap=.5); X=G.xi(q); m=max(X,key=X.get)
    L=f'{R} {a:.9f} {zh:.7f} {X[m]:.1e} {m} ok={ok} ka={G.par["ka"]} dl={dl} {kw} t{time.time()-t:.0f}'; print(L,flush=True); fo.write(L+'\n'); fo.flush()
    if not ok: sys.exit()
    if ok: save(G,q,a,zh,f's_R{R:g}_N{N}.pkl'); G0,q0,a0,z0=G,q,a,zh; hist.append((R,a,zh))
