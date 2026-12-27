# find r with vanishing slow mode (nu^2>0), else follow family through nu^2=0
from map import *
def pt(p,D,f0,qb,w=.02,n=41):
    es=[e for e in edges(p,D,f0,qb-w,qb+w,n) if e[4]>14 and abs(e[8])<1e-3]
    return min(es,key=lambda e:abs(e[1]-qb)) if es else None
def follow(p,D,f0,qb,df,N):
    out=[];dq=0
    for i in range(N):
        e=pt(p,D,f0,qb+dq) or pt(p,D,f0,qb+dq,.08,161)
        if not e: break
        dq=e[1]-qb if i else 0; qb=e[1]; out.append((f0,)+e)
        f0+=df
    return out
def fmt(o): return 'f0=%.6f qb0=%.6f r=%.5f nu2=%+.5f kL=%.1f nodes=%d slow=%+.4f %+.4f'%(o[0],o[2],o[3],o[4],o[5],o[6],o[7],o[8])
if __name__=='__main__':
    D,x,f0,qb,df,N=[float(a) for a in sys.argv[1:7]]; p=P(D,D*x)
    for o in follow(p,D,f0,qb,df,int(N)): print(fmt(o),flush=True)
