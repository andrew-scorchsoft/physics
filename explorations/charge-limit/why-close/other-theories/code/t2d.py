from sphd import *
import sys,os
CC=float(os.environ.get("CC","1"))
def family(s,Del,q,mus):
    U0,m0=start(s,Del,q,.1);U1,m1=start(s,Del,q,.12);res={}
    o=s.cont(U0,m0,U1,m1,Del,q,'mu',.02,400,stop=lambda l,U:l>max(mus)+.3,dsmax=.15)
    for m in mus:
        for l,U in o:
            if l>m:
                U,ok=s.newton(U,Del,q,m)
                if ok:res[m]=U
                break
    return res,o[-1][0]
def qfold(s,Del,q,mu,U,steps=250,ds=.03):
    V,ok=s.newton(U,Del,q-.01,mu)
    if not ok:return None
    st={'m':q}
    def stop(l,U):
        st['m']=min(st['m'],l);return l>st['m']+.02
    o=s.cont(U,q,V,q-.01,Del,mu,'q',ds,steps,stop=stop,dsmax=.1)
    k=min(range(len(o)),key=lambda i:o[i][0]);i=s.info(o[k][1])
    return o[k][0],len(o)-1-k,i
if __name__=='__main__':
    Del=float(sys.argv[1]);q=float(sys.argv[2]);N=int(sys.argv[3]);al=float(sys.argv[4]);mus=[float(a) for a in sys.argv[5:]]
    m2=Del*(Del-3);print('Delta',Del,'weak',Del,'scale-inv',np.sqrt(max(0,2*m2)),'horizon',np.sqrt(max(0,2*m2+3)),'N',N)
    s=S(N,CC,al);r,mm=family(s,Del,q,mus);print('reached mu',mm)
    for m in mus:
        if m in r:
            f=qfold(s,Del,q,m,r[m])
            if f: print('mu %.3f qfold %.4f (past-fold steps %d) psi0 %.3f N0 %.4f Gmin %.3f ratio %.3f D0 %.3f'%(m,f[0],f[1],f[2]['psi0'],f[2]['N0'],f[2]['Gmin'],f[2]['ratio'],f[2]['D0']),flush=True)
