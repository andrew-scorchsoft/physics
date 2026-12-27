from g import *
import itertools
def lat_in(v,B):  # is v in integer span of rows B
    c,_,_,_=np.linalg.lstsq(B.T,v,rcond=None); return np.allclose(B.T@c,v,atol=1e-6) and np.allclose(c,np.round(c),atol=1e-6)
def weyl(th):
    gens=[]; D=th.D
    for r in th.pos:
        # coroot in ambient: <r,v>r^v ; r^v prop to r/K-form ; use r^v=2 r/|r|^2 for all (ambient Euclid on each node)
        gens.append(np.eye(D)-np.outer(2*r/(r@r),r))
    G={tuple(np.round(np.eye(D),6).ravel()+0.)}; fr=[np.eye(D)]
    while fr:
        nf=[]
        for g in fr:
            for h in gens:
                m=h@g; k=tuple(np.round(m,6).ravel()+0.)
                if k not in G: G.add(k); nf.append(m)
        fr=nf
    return [np.array(g).reshape(D,D) for g in G]
print("A. all near-lattice solutions, by node lattice point; L = coroot lattice and one larger L")
for nm,n,extra in [("SYMG2",2,None),("SpAF",2,None),("SYMB",2,np.array([1.,0])),("SYMA",3,np.array([1,1,-2])/3)]:
    th=theory(nm,n)
    for eta in (-1,1):
        cb=th.cb.copy()
        for L in ([0] if extra is None else [0,1]):
            th.cb=cb.copy()
            if L:   # replace basis: find basis of span(cb,extra)
                best=None
                for i in range(len(cb)):
                    B=cb.copy(); B[i]=extra
                    if all(lat_in(c,B) for c in cb): best=B
                if best is None: print("no basis");continue
                th.cb=best
            ev=Ev(th,.25*np.exp(.4j*pi),eta); K=(th.cb*th.K)@th.cb.T; dK=int(round(np.linalg.det(K))); W=weyl(th)
            R=6 if nm!="SYMA" else 9; seen=set(); sols=[]
            for lam in itertools.product(range(-R*2,R*2+1),repeat=len(th.cb)):
                c=np.linalg.solve(K,th.cb@th.rho+np.array(lam)); f=tuple(np.round((c+1e-9)%1,6)%1)
                if f in seen: continue
                seen.add(f)
                if len(seen)>dK: break
                u,res=ev.newton(ev.om*(np.array(f)@th.cb)+0j)
                # vector multiplet factor
                v=np.exp((ev.lth(th.pos@u)+ev.lth(-th.pos@u)).sum()); sols.append((u,abs(v),res))
            phys=[u for u,v,r in sols if v>1e-8]
            u0,_=ev.newton(ev.om*th.tst+0j); t0=u0/ev.om
            ok=sum(any(lat_in((w@t0-u/ev.om).real,th.cb) and abs((w@t0-u/ev.om).imag).max()<1e-8 for w in W) for u in phys)
            print(nm,eta,"L",L,"points mod L",len(seen),"=det K",dK,"max res %.0e"%max(r for _,_,r in sols),"Z!=0:",len(phys),"|W|",len(W),"in the W x L orbit:",ok,"largest |vector factor| at Z=0 points %.0e"%max([v for _,v,_ in sols if v<=1e-8]+[0]),flush=True)
            # random search in slab
            rng=np.random.default_rng(1); cnt=0; bad=0
            for _ in range(150):
                a=rng.uniform(-.1,.1,len(th.cb))@th.cb; b=rng.uniform(-1.5,1.5,len(th.cb))@th.cb
                try: u,res=ev.newton(a+ev.om*b,60)
                except Exception: continue
                im=u.imag/ev.om.imag; re=(u-im*ev.om).real
                if res>1e-9 or max(abs(M@re).max() for M,_,_ in th.mat)>.15: continue
                cnt+=1; v=abs(np.exp((ev.lth(th.pos@u)+ev.lth(-th.pos@u)).sum()))
                tt=u/ev.om
                # match to list mod L
                if not any(lat_in((tt-s/ev.om).real,th.cb) and abs((tt-s/ev.om).imag).max()<1e-7 for s,_,_ in sols): bad+=1
            print("   random starts landing in the slab:",cnt,"not in the list:",bad)
        th.cb=cb
print("B. stabiliser count")
th=theory("SOSp",2); W=weyl(th); ev=Ev(th,.6*np.exp(.4j*pi),-1); u,_=ev.newton(ev.om*th.tst+0j); t=u/ev.om
Z=[np.zeros(5),np.array([1,0,0,0,0.]),np.array([.5]*5),np.array([.5,.5,-.5,.5,.5])]
allm=np.vstack([m for m,_,_ in th.mat]); print("|W|",len(W))
for z in Z: 
    assert np.allclose(allm@z,np.round(allm@z)); hit=[w for w in W if lat_in(w@th.tst+z-th.tst,th.cb)]
    d=(t-th.tst); print("z",z,"Weyl elements:",len(hit),"moves delta by %.0e"%max(abs(w@d-d).max() for w in hit))
