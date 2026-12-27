from star import *
D,q=float(sys.argv[1]),float(sys.argv[2])
for f0 in map(float,sys.argv[3:]):
    A=np.geomspace(0.05,40,60); sd=[run(D,q*D,f0,a,xmax=12)[0] for a in A]
    fl=[(A[i],A[i+1],sd[i],sd[i+1]) for i in range(len(A)-1) if sd[i]!=sd[i+1]]
    print(f0,''.join('+' if v>0 else '-' if v<0 else '0' for v in sd),end=' ')
    for lo,hi,a,b in fl:
        if a>0: lo,hi=hi,lo
        lo,hi=crit(D,q*D,f0,lo,hi)
        s,g=info(D,q*D,f0,lo); x=s.t;k=len(x)
        R=s.y[2];ph=s.y[6];H=s.y[1];h=s.y[0]
        L2=lambda R:R/np.sqrt(1+6*R*R)
        # y=rho-like coordinate from h
        yy=np.sqrt(np.abs(h))
        w=np.where((g<0.02)&(x>0))[0]
        if len(w)<3: print('A0=%.5f no plateau'%lo,'x=%.1f R=%.3f'%(x[-1],R[-1]),end='; ');continue
        im=w[np.argmin(np.abs(g[w]))]
        im=w[len(w)//2]
        print('A0=%.8f r=%.5f..%.5f nu2=%.4f nodes=%d len x=%.1f'%(lo,R[w[0]],R[w[-1]],nu2(D,q*D,R[im]),np.sum(np.diff(np.sign(ph[:w[-1]]))!=0),x[w[-1]]),end='; ')
    print(flush=True)
