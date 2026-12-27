from radii import *
def coef(p,D,f0,qb,frac=.75,w=.004):
    # amplitude ratio slow/total at fixed kL=12
    b=[e for e in edges(p,D,f0,qb-w,qb+w,17) if e[4]>13 and abs(e[8])<1e-3]
    if not b: b=[e for e in edges(p,D,f0,qb-.03,qb+.03,121) if e[4]>13 and abs(e[8])<1e-3]
    e=min(b,key=lambda e:abs(e[1]-qb))
    s=p.run(f0,e[1]/p.q,60,dense=True); R=e[2]; k=np.sqrt(6+1/R**2); nu=np.sqrt(max(e[3],0)); y=s.sol(12/k)
    return (y[6]/k+(.5+nu)*y[5])*np.exp(6-12*nu),e
if __name__=='__main__':
    D,x,f1,f2,qb=[float(a) for a in sys.argv[1:6]]; p=P(D,D*x); 
    c1,e1=coef(p,D,f1,qb); c2,e2=coef(p,D,f2,e1[1]); 
    for _ in range(12):
        f3=f2-c2*(f2-f1)/(c2-c1); c3,e3=coef(p,D,f3,e2[1]); f1,c1,f2,c2,e2=f2,c2,f3,c3,e3
        if abs(f1-f2)<1e-9: break
    print('D',D,'x',x,'f0=%.7f qb0=%.6f r=%.6f nu2=%.5f nodes=%d c=%.1e'%(f2,e2[1],e2[2],e2[3],e2[5],c2),flush=True)
