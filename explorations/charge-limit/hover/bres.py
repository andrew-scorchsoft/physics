from g3 import *; from bare import *; import glob
from scipy.interpolate import CubicSpline
H='../cl-heavy/'
def prho(g,U):
    R=g.R[1:-1]; q=np.einsum('j,ij->i',g.Dz[0],U[1:-1,:,5]); x=np.log(R); o=np.argsort(x); return -.5*CubicSpline(x[o],(q*(1+R*R)**-4.)[o]).integrate(x.min(),x.max())
def refine(f,nt,ny,al,yg,refads=True):
    d=pickle.load(open(H+f,'rb')); g0=G3(d['nt'],d['y'],d.get('De',8.),d.get('q',8.),d.get('al',1.5)); U=d['U']
    if d.get('De') is None or np.abs(U[...,6]).max()<1e-12: U=U.copy(); U[...,6]=0
    g=G3(nt,ygrid(ny,*yg),g0.De,g0.q,al); g.setref(regrid(g0,d['Ur'],g) if d.get('Ur') is not None and not refads else None); V=regrid(g0,U,g); r=g.newton(V,d['a'],itmax=10); 
    return (None,None,prho(g0,U)) if r is None else (g,r[0],prho(g,r[0]))
if __name__=='__main__':
    for f in sys.argv[1:]:
        for nt,ny,al,yg in ((28,90,1.,(.6,.15,1.5)),(28,130,1.,(.6,.15,1.5)),(36,110,.6,(.6,.15,1.5)),(36,110,1.5,(.6,.15,1.5))):
            t0=time.time() if 'time' in globals() else 0; g,U,p=refine(f,nt,ny,al,yg); print(f,nt,ny,al,g is not None,'%.6f'%p, '' if g is None else 'xi2 %.1e'%g.diag(U,1.)['xi2'],flush=True)
