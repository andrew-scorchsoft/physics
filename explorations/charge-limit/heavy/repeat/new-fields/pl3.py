from pl2 import *
def inv(par,S):
    """scale-free numbers: rho/mu^2, <O>/mu^Dl, IR warp e^A = C mu (e^B/mu)^zeta and grand potential via conserved charge"""
    m2,q2,ze,L=par[:4]; y=S.y; r=S.t; i=np.argmin(np.abs(y[0]-1)+np.abs(y[1]-1)+np.abs(y[4])+1e3*(y[1]>1.2)); Nt=np.exp(y[6,i]-r[i]); Nx=np.exp(y[7,i]-r[i]); E,p=y[2,i],y[3,i]
    # A_t=e^A p -> mu e^{-..}: A_t/Nt = mu - rho e^{-r}..., charge rho=e^{2B}E/Nx^2
    rho=np.exp(2*y[7,i])*E/Nx**2; mu=np.exp(y[6,i])*p/Nt+rho*np.exp(-r[i]); f=np.exp(8*r[i]); C=(1/Nt/mu)/(1/Nx/mu)**ze
    return dict(rho_mu2=rho/mu**2,C=C,ri=r[i],mu=mu,Nt=Nt,Nx=Nx,i=i)
def prof(par,S,d,npt=14):
    y,r=S.y,S.t; ii=np.unique(np.linspace(0,d['i'],npt).astype(int)); 
    for i in ii: print('    e^B/(Nx mu) %.3e redshift e^A/e^B.. %.3e phi %.5f E2 %.4f q2A2/h %.3f'%(np.exp(y[7,i])/d['Nx']/d['mu'],np.exp(y[6,i]-y[7,i])*d['Nx']/d['Nt'],y[4,i],y[2,i]**2,par[1]*y[3,i]**2))
if __name__=='__main__':
    rat=float(sys.argv[1]); p=run(rat,verb=False); eps=1e-3; cs=np.linspace(0,2*np.pi,121); K=[]
    for c in cs: S=shoot(p,c,1,eps); ph=S.y[4]; K.append((np.sign(ph[-1]),int((np.diff(np.sign(ph))!=0).sum())))
    print('RN: rho/mu2 = 0.57735')
    for i in range(120):
        if K[i]!=K[i+1]:
            c,k0,k1,S0,S1=branch(p,cs[i],cs[i+1],eps); S=S0; d=inv(p,S); y=S.y[:,d['i']]
            if abs(y[0]-1)+abs(y[1]-1)>.01: continue
            print('c %.6f nodes %d|%d rho/mu2 %.6f C %.4g'%(c,k0[1],k1[1],d['rho_mu2'],d['C'])); 
            if len(sys.argv)>2: prof(p,S,d)
