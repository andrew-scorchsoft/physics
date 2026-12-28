from ev import *
f,Ns,Nx,m=sys.argv[1],*[int(x) for x in sys.argv[2].split(',')];kw=eval('dict(%s)'%sys.argv[3]);sh=[complex(x) for x in sys.argv[4].split(',')]
b=Bg(f if '/' in f else D_+f+'.npz')
if kw.pop('ads',0): b.u=0*b.u;b.J=0*b.J
import op;op.DAMP[:]=kw.pop('damp',[0.,0.])
o=(Op if 'smin' in kw else Op2)(b,Ns,Nx,m,**kw)
X_,TH=None,None
if 'smin' in kw: zt=np.exp(o.S+1j*np.arccos(np.clip(o.XI,-1,1)));W=(zt-b.z0)/(zt+b.z0)
else: W=o.X+1j*o.Y
for s in sh:
    s=s if s.imag else s.real
    l,V=eigs_near(o,s,8);print('shift',s)
    for k in range(len(l)):
        if l[k].real<.02: continue
        X=np.abs(V[:,k]).reshape(-1,o.nf);X=X*np.array([o.rho**powr(n,m) for n in o.names]).T;X/=X.max();i=np.unravel_index(X.argmax(),X.shape)
        print('  ',np.round(l[k],4),'peak W=%.3f%+.3fi'%(W[i[0]].real,W[i[0]].imag),{n:round(float(X[:,j].max()),2) for j,n in enumerate(o.names) if X[:,j].max()>.1},flush=True)
