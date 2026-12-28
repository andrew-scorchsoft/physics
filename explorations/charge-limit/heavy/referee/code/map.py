from fam import *
def edges(p,D,f0,qlo,qhi,n):
    g=np.linspace(qlo,qhi,n)/p.q; s=[p.opens(f0,b) for b in g]; res=[]
    for i in range(n-1):
        if s[i]!=s[i+1]:
            lo,hi=g[i],g[i+1]; sl=s[i]
            for _ in range(70):
                m=(lo+hi)/2
                if m in(lo,hi): break
                if p.opens(f0,m)==sl: lo=m
                else: hi=m
            d=p.run(f0,lo,60,dense=True); e=p.run(f0,hi,60,dense=True)
            L=np.linspace(.01,min(d.t[-1],e.t[-1]),4000); a=d.sol(L); b=e.sol(L)
            bad=np.abs(a[4]-b[4])>1e-7; j=(np.argmax(bad)-1) if bad.any() else len(L)-1; j=max(j,1)
            R=a[3][j]; n2=nu2(D,p.q,R); k=np.sqrt(6+1/R**2); nu=np.sqrt(max(n2,0))
            nodes=int(np.sum(np.diff(np.sign(a[5][:j+1]))!=0))
            sl2=[(a[6][q]/k+(.5+nu)*a[5][q])/abs(a[5][q]) for q in (j,int(.8*j))]
            res.append((sl,lo*p.q,R,n2,k*L[j],nodes,sl2[0],sl2[1],a[4][j]))
    return res
if __name__=='__main__':
    D,x,ql,qh,n=float(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]); p=P(D,D*x)
    for f0 in map(float,sys.argv[6:]):
        for r in edges(p,D,f0,ql,qh,n): print(f0,'%+d qb0=%.6f r=%.5f nu2=%+.4f kL=%.1f nodes=%d slow=%+.4f %+.4f Rp=%.1e'%r,flush=True)
