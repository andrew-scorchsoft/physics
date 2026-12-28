from planar import *
def branch(par,c0,c1,eps):
    # classify by sign of phi when it blows (|phi|>.6) after leaving; bisect
    def cl(c):
        S=shoot(par,c,1,eps); y=S.y; ph=y[4]; return S,(np.sign(ph[-1]),int((np.diff(np.sign(ph))!=0).sum()))
    S0,k0=cl(c0); S1,k1=cl(c1)
    for _ in range(60):
        cm=.5*(c0+c1); S,k=cl(cm)
        if k==k0: c0=cm; S0=S
        else: c1=cm; S1=S
    return cm,k0,k,S0,S1
if __name__=='__main__':
    rat=float(sys.argv[1]); p=run(rat,verb=False); eps=1e-3; cs=np.linspace(0,2*np.pi,61); K=[]
    for c in cs: S=shoot(p,c,1,eps); ph=S.y[4]; K.append((np.sign(ph[-1]),int((np.diff(np.sign(ph))!=0).sum()))); 
    for i in range(60):
        if K[i]!=K[i+1]:
            c,k0,k1,S0,S1=branch(p,cs[i],cs[i+1],eps); y=S0.y; r=S0.t; j=min(np.abs(y[4]).argmin(),len(r)-1); g=np.nonzero(np.abs(y[4])<1e-3)[0]
            i1=np.argmin(np.abs(y[0]-1)+np.abs(y[1]-1)+np.abs(y[4])); print('c %.6f %s|%s'%(c,K[i],K[i+1]),'best AdS point r %.2f a %.5f b %.5f phi %.1e  mu %.5g E %.3g'%(r[i1],y[0,i1],y[1,i1],y[4,i1],y[3,i1]*np.exp(0),y[2,i1]))
