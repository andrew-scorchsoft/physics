import numpy as np,sys
def an(fn,k=2,C=1.):
    d=np.loadtxt(fn); t=d[:,0].astype(int); q=d[:,1]; ph=d[:,2]+1j*d[:,3]; ref=ph.mean(); ref/=abs(ref); W=(ph/ref)
    bl=[]
    for th in np.unique(t):
        I=np.where(t==th)[0]; bl+=[b for b in np.array_split(I,12)]
    def st(sel):
        w=W[sel];s=q[sel];r=d[sel,4]; Z=w.mean(); m1=(w*s).mean()/Z;m2=(w*s*s).mean()/Z
        g=[(w*np.exp(-v*s/(16*C))).mean()/Z for v in (.5,1,3,-.25)]
        return np.array([Z,m1/(24*C*k),m2/m1**2*3/5]+[x*(1+k*v)**1.5 for x,v in zip(g,(.5,1,3,-.25))])
    full=st(np.arange(len(q))); J=np.array([st(np.concatenate([b for j,b in enumerate(bl) if j!=i])) for i in range(len(bl))]); n=len(bl)
    err=np.sqrt((n-1)*np.mean(np.abs(J-J.mean(0))**2,0))
    print(fn,'phase of Z mean',np.round(ref,3))
    for a,b,c in zip(['<phase>','<s^2>/(24Ck)','(3/5)<s^4>/<s^2>^2','Z(v=.5)(1+kv)^1.5/Z(0)','v=1','v=3','v=-.25'],full,err): print(f'   {a:26s} {b.real:.4f}{b.imag:+.4f}i +- {c:.4f}')
for f in sys.argv[1:]: an(f)
