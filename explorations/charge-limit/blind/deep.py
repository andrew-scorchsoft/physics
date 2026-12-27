# continuation in delta=ln(A/B at axis), a unknown, fixed q
from cont import *
def deep(s,q,dmax=20.,st=.25,amax=1e3,log=True,every=4,ret=False):
    L,a,r=start(s,q); r=s.newton(r[0],q,r[2],cond=(np.eye(5*s.n)[4*s.n],0.,.03)); n=s.n
    if r is None: return []
    c=np.zeros(5*n); c[0]=1; c[n]=-1
    def tr(X): 
        Y=X.copy(); Y[4*n:]=np.log(np.abs(X[4*n:])); Y[3*n:4*n]=np.log(np.abs(X[3*n:4*n])); return Y
    def it(Y): 
        X=Y.copy(); X[4*n:]=np.exp(Y[4*n:]); X[3*n:4*n]=np.exp(Y[3*n:4*n]); return X
    d0=c@r[0]; Y0=tr(r[0]); a0=r[2]; hist=[(d0,Y0,np.log(a0))]; out=[]
    de=d0; k=0; h=-.02
    while -de<dmax:
        dn=de+h
        H=hist[-3:]
        if len(H)==1: Yg,ag=H[0][1],H[0][2]
        else:
            w=[np.prod([(dn-H[j][0])/(H[i][0]-H[j][0]) for j in range(len(H)) if j!=i]) for i in range(len(H))]
            Yg=sum(wi*Hi[1] for wi,Hi in zip(w,H)); ag=sum(wi*Hi[2] for wi,Hi in zip(w,H))
        r=None
        if np.abs(Yg).max()<60: r=s.newton(it(Yg),q,float(np.exp(ag)),cond=(c,0.,dn),itmax=10)
        if r is None or r[0][4*n:].min()<=0 or r[0][3*n:4*n].min()<=0:
            h/=2
            if abs(h)<1e-4: print('stuck',de); break
            continue
        de=dn; hist.append((dn,tr(r[0]),np.log(r[2]))); d=s.diag(r[0],q); d.update(a=r[2],q=q,delta=de); 
        if ret: d['X']=r[0]
        out.append(d); k+=1; h=max(-st,h*1.4)
        if log and k%every==0: print('de=%.3f a=%.6f phi0=%.4f vev=%.4g vevr^(1/D)/a=%.4f B0=%.4f Kax=%.4f Kmax=%.4f zz=%.1e sz=%.1e'%(de,r[2],d['phi0'],d['psi'],abs(d['vevr'])**(1/s.De)/r[2],d['B0'],d['Kax'],d['Kmax'],d['zz'],d['sz']),flush=True)
        if r[2]>amax: break
    return out
if __name__=='__main__':
    De=float(sys.argv[1]); De=int(De) if De==int(De) else De; q=float(sys.argv[2]); N=int(sys.argv[3]); kap=float(sys.argv[4]); dm=float(sys.argv[5])
    s=P(N,De,kap); print('De',De,'q',q,'q/qW',q/De,'onset',onset(q,De)); deep(s,q,dm,every=int(sys.argv[6]) if len(sys.argv)>6 else 8)
