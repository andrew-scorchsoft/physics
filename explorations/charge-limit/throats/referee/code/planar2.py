from planar import *
D=float(sys.argv[1]); m2=D*(D-3)
def cls(s): return -1 if len(s.t_events[0]) else (1 if len(s.t_events[1]) else (9 if len(s.t_events[3]) else 0))
def analyse(s,m2,q,D):
    y=s.y; x=s.t; b=y[4]
    i=np.argmin(np.abs(y[5])+ (y[4]<.9)*10) ; 
    # mu, charge, energy in units of mu: rho=e^x ; R=exp(int b)
    return i
for r in map(float,sys.argv[2:]):
    q=r*D; y0,w,V,G=modes(m2,q); I=[i for i in range(7) if w[i].real>1e-6]; I.sort(key=lambda i:-w[i].real)
    fams=[]
    if abs(w[I[0]].imag)>1e-9:
        v=V[:,I[0]]; T=2*np.pi/abs(w[I[0]].imag); lam=w[I[0]]
        g=lambda t:(1e-5*np.exp(1j*t)*v).real; fams=[(g,np.linspace(0,2*np.pi,241),'spiral')]
    else:
        a,b=(V[:,I[0]].real,V[:,I[1]].real); la,lb=w[I[0]].real,w[I[1]].real
        a=a/np.linalg.norm(a);b=b/np.linalg.norm(b)
        for sa in(1,-1):
            for sb in (1,-1): fams.append((lambda t,sa=sa,sb=sb:sb*1e-6*b*min(1,np.exp(t))+sa*1e-6*a*min(1,np.exp(-t)),np.linspace(-14,14,113),'%+d%+d'%(sa,sb)))
    out=[]
    for g,T,nm in fams:
        c=[cls(shoot(m2,q,y0,g(t),200)) for t in T]
        for i in range(len(T)-1):
            if c[i]*c[i+1]==-1:
                lo,hi=T[i],T[i+1]
                for _ in range(55):
                    m=.5*(lo+hi); k=cls(shoot(m2,q,y0,g(m),200))
                    if k==c[i]: lo=m
                    else: hi=m
                s=shoot(m2,q,y0,g(lo),200); y=s.y; x=s.t
                gb=np.abs(y[4]-1)+np.abs(y[5])*5; j=np.argmin(gb+(x<x[-1]*.3)*5)
                n=np.sum(np.diff(np.sign(y[5][:j+1]))!=0); mono=np.all(np.diff(y[5][:j+1])<1e-7)
                # planar invariants at j: h=rho^2H, A=rho E, R=exp(int b dx)
                R=np.exp(np.sum(.5*(y[4][1:j+1]+y[4][:j])*np.diff(x[:j+1])))
                rho=np.exp(x[j]); hR2=y[0][j]*rho**2/R**2; Rp=y[4][j]*R/rho; Q=R*R*y[3][j]; Ainf=rho*y[2][j]+Q/(R*Rp)
                # rescale t: gtt=-R^2 c^2, c^2=hR2 ; mu=Ainf/c ; charge density Q (per unit R=1 metric) ; energy density via first law eps=2/3 mu rho
                mu=Ainf/np.sqrt(hR2); out.append((nm,T[i],c[i],'b=%.6f phi=%.1e x=%.1f n=%d mono=%s'%(y[4][j],y[5][j],x[j],n,mono),'Q/mu^2=%.5f (RN %.5f)'%(abs(Q)/mu**2/1.0,1/np.sqrt(3))))
        print(r,nm,''.join({-1:'-',1:'+',9:'c',0:'0'}[k] for k in c))
    for o in out: print('   ',o,flush=True)
