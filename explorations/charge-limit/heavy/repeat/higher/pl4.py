from pl3 import *
from scipy.interpolate import interp1d
def solve(rat):
    p=run(rat,verb=False); eps=1e-3; out=[]
    cs=np.linspace(0,2*np.pi,121); K=[]
    for c in cs: S=shoot(p,c,1,eps); ph=S.y[4]; K.append((np.sign(ph[-1]),int((np.diff(np.sign(ph))!=0).sum())))
    for i in range(120):
        if K[i]!=K[i+1]:
            c,k0,k1,S0,S1=branch(p,cs[i],cs[i+1],eps); d=inv(p,S0); y=S0.y[:,d['i']]
            if abs(y[0]-1)+abs(y[1]-1)>.01: continue
            i1=d['i']; Y=S0.y[:,:i1+1]; nodes=min(k0[1],k1[1]); f=rhs(p[0],p[1]); 
            kk=[]
            for j in range(i1+1):
                a,b,E,q,ph,dp=Y[:6,j]; dy=f(0,Y[:,j]); kk.append(4*((dy[0]+a*a)**2+2*(a*b)**2+2*(dy[1]+b*b)**2+b**4))
            out.append((nodes,c,d['rho_mu2'],d['C'],(Y[2]**2).max(),(p[1]*Y[3]**2).max(),max(kk),Y[4].max()))
    return out
if __name__=='__main__':
    for r in sys.argv[1:]:
        print(r); 
        for o in solve(float(r)): print('  nodes %d c %.5f rho/mu2 %.6f C %.4g E2max %.4f p2max %.3f Kmax %.2f phimax %.5f'%o)
