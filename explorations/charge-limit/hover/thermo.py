from track import *; import glob
def pr_smooth(f):
    d=pickle.load(open(f,'rb')); g=G2(d['nt'],d['y'],8.,8.,d.get('al',1.5)); U=d['U']; R=g.R[1:-1]; q=np.einsum('j,ij->i',g.Dz[0],U[1:-1,:,5]); 
    from scipy.interpolate import CubicSpline
    x=np.log(R); w0=(q*(1+R*R)**-4.)[np.argmin(R)]; return d['a'],-.25*w0-.5*CubicSpline(x[::1] if x[0]<x[-1] else x[::-1],(q*(1+R*R)**-4.)[::1 if x[0]<x[-1] else -1]).integrate(x.min(),x.max())
def pr_hole(g,U):
    k=6; w=fornberg(1.,g.y[-k:],1)[:,1]; Q=U[-1,:,5]; dA=2*Q+np.tensordot(w,U[-k:,:,5],1); c=g.c; rho=dA*g.sg*(1-c)/2/(4*np.pi); z0=g.p['z0']
    cp=4*g.ep**2/((1+g.C)+g.ep**2*(1-g.C))**2; return 2*np.pi*(fejer(g.nt)*cp/(1-c)**2*rho*(1+z0**2*g.rb**2)**-4.).sum()
if __name__=='__main__':
    H='../cl-heavy/'; out={}
    L=sorted(pr_smooth(f) for f in glob.glob(H+'bare_A_n8_a*.pkl')); print('bare',[(round(a,3),round(p,5)) for a,p in L if a>5.9])
    print('bare_C/B',sorted((round(a,3),round(p,5)) for a,p in map(pr_smooth,glob.glob(H+'bare_C_n8_a*.pkl')+glob.glob(H+'bare_B_n8_a*.pkl'))))
    print('hairy',[(f[len(H):],)+tuple(np.round(pr_smooth(f),5)) for f in sorted(glob.glob(H+'r8b_*.pkl')+glob.glob(H+'v8*.pkl')+glob.glob(H+'r8_k*.pkl'))])
    for f in sys.argv[1:]:
        g,U=load(f); d=g.info(U); print(f,'a %.5f T %.5f rp %.5f <p rho> %.6f'%(d['a'],d['T'],d['rp'],pr_hole(g,U)))
