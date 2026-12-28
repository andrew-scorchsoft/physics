from round import *
def throat(p,D,f0,blo,bhi):
    lo,hi=blo,bhi
    for _ in range(70):
        m=(lo+hi)/2
        if m in(lo,hi): break
        if p.opens(f0,m)==1: hi=m
        else: lo=m
    y=p.run(f0,lo,60); y2=p.run(f0,hi,60)
    # plateau: where R' minimal (away from centre)
    i=np.argmin(np.where(y.y[4]>0,np.abs(y.y[4]),9)[:]) if False else None
    # trust region: where lo and hi trajectories agree
    d=p.run(f0,lo,60,dense=True); e=p.run(f0,hi,60,dense=True)
    L=np.linspace(.01,min(d.t[-1],e.t[-1]),4000); a=d.sol(L); b=e.sol(L)
    good=np.abs(a[4]-b[4])<1e-7
    j=np.argmin(good) if not good.all() else len(L)-1
    j=max(j-1,0); 
    R=(a[3][j]+b[3][j])/2; Rs=a[3][:j+1]
    n2=nu2(D,p.q,R); k=np.sqrt(6+1/R**2); nu=np.sqrt(max(n2,0))
    nodes=int(np.sum(np.diff(np.sign(a[5][:j+1]))!=0))
    # slow-mode content at a couple of places
    out=[]
    for jj in (j,int(.85*j)):
        f,fp=a[5][jj],a[6][jj]; out.append((fp/k+(.5+nu)*f)/abs(f))
    return dict(f0=f0,b0=lo*p.q,r=R,nu2=n2,L=L[j],kL=k*L[j],nodes=nodes,slow=out,Rp=a[4][j],f=a[5][j])
def bracket(p,f0,qlo,qhi,n=60):
    g=np.linspace(qlo,qhi,n)/p.q; s=[p.opens(f0,b) for b in g]; res=[]
    for i in range(n-1):
        if s[i]!=1 and s[i+1]==1: res.append((g[i],g[i+1]))
    return res
if __name__=='__main__':
    D=float(sys.argv[1]); x=float(sys.argv[2]); f0s=np.linspace(float(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5])); p=P(D,D*x)
    m=np.sqrt(p.m2)
    for f0 in f0s:
        for br in bracket(p,f0,m,m*1.5):
            t=throat(p,D,f0,*br)
            print(f"f0={t['f0']:.4f} qb0={t['b0']:.6f} r={t['r']:.5f} nu2={t['nu2']:+.4f} kL={t['kL']:.1f} nodes={t['nodes']} slow={t['slow'][0]:+.4f},{t['slow'][1]:+.4f} Rp={t['Rp']:.1e}",flush=True)
