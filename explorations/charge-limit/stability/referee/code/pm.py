# eigenvalues near shifts, listing scalar content: physical = fraction of |scalar| relative to metric (orthonormal)
from ev import *
import op
f,Ns,Nx,m=sys.argv[1],*[int(x) for x in sys.argv[2].split(',')];kw=eval('dict(%s)'%sys.argv[3]);sh=[complex(x) for x in sys.argv[4].split(',')];kk=int(sys.argv[5]) if len(sys.argv)>5 else 16
op.SYM[0]=kw.pop('sym',1);op.DAMP[:]=kw.pop('damp',[0.,0.])
b=Bg(f if '/' in f else D_+f+'.npz');o=Op2(b,Ns,Nx,m,**kw)
D=1-o.X**2-o.Y**2
for s in sh:
    s=s if s.imag else s.real
    l,V=eigs_near(o,s,kk);print('shift',s)
    for k in range(len(l)):
        X=np.abs(V[:,k]).reshape(-1,o.nf);X=X*np.array([o.rho**powr(n,m) for n in o.names]).T
        ph=np.hypot(X[:,o.names.index('pr')],X[:,o.names.index('pi')])*D**(b.De-1);me=X[:,[j for j,n in enumerate(o.names) if n[0] not in 'Ap']].max(1)
        print('   ',np.round(l[k],4),'scalar/metric %.3f'%(ph.max()/me.max()),'peak metric W=%.3f'%o.X[me.argmax()],'peak scalar W=%.3f'%o.X[ph.argmax()],flush=True)
