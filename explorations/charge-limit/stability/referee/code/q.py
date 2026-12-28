from ev import *
import op
def go(f,N,m,kw,sh,k=10):
    kw=dict(kw);op.SYM[0]=kw.pop('sym',2);ads=kw.pop('ads',0);lam=kw.pop('fac',None);b=Bg(f if '/' in f else D_+f+'.npz')
    if ads: b.u=0*b.u;b.J=0*b.J
    o=Op2(b,N[0],N[1],m,verb=False,**kw)
    for s in sh:
        s=s if complex(s).imag else complex(s).real
        l,V=eigs_near(o,s,k);X=np.abs(V).reshape(-1,o.nf,V.shape[1])
        print(N,kw,'ads' if ads else '',s,[(complex(np.round(l[j],3)),float(np.round(np.hypot(o.X,o.Y)[X[:,:,j].max(1).argmax()],3)),o.names[X[:,:,j].max(0).argmax()]) for j in range(len(l)) if l[j].real>.004 and l[j].imag>-1e-9],flush=True)
if __name__=='__main__': exec(sys.argv[1])
