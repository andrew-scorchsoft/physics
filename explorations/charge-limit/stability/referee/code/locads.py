from ev import *
import pickle
f,Ns,Nx,m=sys.argv[1],*[int(x) for x in sys.argv[2].split(',')];kw=eval('dict(%s)'%sys.argv[3]);sh=[complex(x) for x in sys.argv[4].split(',')]
b=Bg(D_+f+".npz");b.u=0*b.u;b.J=0*b.J;o=Op(b,Ns,Nx,m,**kw)
for s in sh:
    s=s if s.imag else s.real
    l,V=eigs_near(o,s,8);print('shift',s)
    for k in range(8):
        if l[k].real<.02: continue
        X=np.abs(V[:,k]).reshape(o.Ns,o.Nx,o.nf);X/=X.max();
        # physical-frame weight: multiply by rho power
        W=X*np.array([ (o.rho.reshape(o.Ns,o.Nx)**powr(n,m)) for n in o.names]).transpose(1,2,0);W/=W.max()
        i=np.unravel_index(W.argmax(),W.shape);print(np.round(l[k],4),'peak s %.3f th %.3f'%(o.s[i[0]],np.arccos(o.xi[i[1]])),{n:round(float(W[...,j].max()),2) for j,n in enumerate(o.names) if W[...,j].max()>.1},'rough s',round(float(np.abs(np.diff(W[:,i[1],i[2]])).sum()),1),'rough x',round(float(np.abs(np.diff(W[i[0],:,i[2]])).sum()),1),flush=True)
