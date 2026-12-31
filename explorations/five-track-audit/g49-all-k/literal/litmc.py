"""AIS on |Pf| weight of the sampler action (own driver, sampler polynomials), then reweight to other phases."""
import sys,numpy as np, time, types; nm=types.ModuleType('nm'); exec(open(__import__('runpy').run_path('../paths.py')['SAMPLER']).read().split('if __name__')[0],nm.__dict__)
seed,n,steps,L=map(int,sys.argv[1:]); t0=time.time()
def pfb(M):
    # batched Pfaffian by 2x2 pivoted elimination
    M=M.copy(); n_=len(M); v=np.ones(n_,complex); I=np.arange(n_)
    for i in range(0,72,2):
        j=i+1+np.argmax(abs(M[:,i,i+1:]),axis=1); sw=j!=i+1; v[sw]*=-1
        r1=M[I,i+1].copy(); M[I,i+1]=M[I,j]; M[I,j]=r1
        c1=M[I,:,i+1].copy(); M[I,:,i+1]=M[I,:,j]; M[I,:,j]=c1
        d=M[:,i,i+1].copy(); v*=d; a=M[:,i,i+2:]; b=M[:,i+1,i+2:]
        o=np.einsum('ni,nj->nij',a,b)/d[:,None,None]; M[:,i+2:,i+2:]-=o-o.transpose(0,2,1)
    return v
def mats(x): return (nm.lin@x.T).T.reshape(len(x),72,72)
rng=np.random.default_rng(seed); v=np.array([.52]*12+([.063]*3+[.34])*6+[.85]*8)
x=rng.normal(size=(n,44))*np.sqrt(v); u,g=nm.get(x); lw=np.zeros(n); G=lambda x:.5*(x*x/v).sum(1)
for j in range(1,steps+1):
    z=(j/steps)**2; lw-=(2*j-1)/steps**2*(u-G(x)); h=(.39-.24*z)*np.sqrt(v)*rng.uniform(.8,1.2,(n,1))
    y=x;p=rng.normal(size=x.shape);uy,gy=u,g;H=.5*(p*p).sum(1)+z*u+(1-z)*G(x)
    for _ in range(L):
        p=p-.5*h*(z*gy+(1-z)*y/v); y=y+h*p; uy,gy=nm.get(y); p=p-.5*h*(z*gy+(1-z)*y/v)
    ok=np.log(rng.random(n))<H-.5*(p*p).sum(1)-z*uy-(1-z)*G(y); x=np.where(ok[:,None],y,x);u=np.where(ok,uy,u);g=np.where(ok[:,None],gy,g)
norm=.5*np.log(2*np.pi*v).sum()+np.log(16)-np.log(2**23*np.pi**23)
M=mats(x); P=pfb(M); W=np.exp(lw+norm); out=[W*P/abs(P)]
phases=[(1,1),(1,-1j),(1,1j),(1,-1),(-1,1j),(-1,-1j),(-1,1)]
for l,q in phases[1:]:
    D=np.ones(72,complex); m=M.copy(); m[:,24:56,24:56]*=l; m[:,56:,56:]*=q; out.append(W*pfb(m)/abs(P))
np.save(f'lit_{seed}.npy',np.array(out)); print(seed,'time',round(time.time()-t0),'X',out[0].mean().round(3),flush=True)
