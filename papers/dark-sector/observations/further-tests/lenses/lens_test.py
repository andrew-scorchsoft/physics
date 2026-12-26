"""A held-out H0LiCOW-13 distance test and a time-delay-degenerate scalar reconstruction.

Rerun with the pinned public chains; see README. The fast Scott-bandwidth
KDE is checked with exact sums at the fitted points (no chain thinning).
"""
import argparse,csv,json
from pathlib import Path
import numpy as np
from scipy.integrate import quad,solve_ivp
from scipy.linalg import solve_triangular
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import minimize_scalar
from branch_bao import background

LENSES=[('B1608',.6304,1.394),('J1206',.745,1.789),('WFI2033',.6575,1.662),('HE0435',.4546,1.693),('PG1115',.311,1.722),('RXJ1131',.295,.654)]
Z=np.array([[a,b] for _,a,b in LENSES]); ZZ=np.unique(Z); SPEED=299792.458
FILENAMES={'J1206':'J1206_final.csv','WFI2033':'wfi2033_dt_bic.dat','HE0435':'HE0435_Ddt_AO+HST.dat','PG1115':'PG1115_AO+HST_Dd_Ddt.dat','RXJ1131':'RXJ1131_AO+HST_Dd_Ddt.dat'}

class Kernel:
    def __init__(self,raw,weights=None,step=.022):
        raw=np.atleast_2d(raw); dim,n=raw.shape
        self.mean=np.average(raw,axis=1,weights=weights)
        cov=np.atleast_2d(np.cov(raw,aweights=weights))
        self.chol=np.linalg.cholesky(cov)
        self.iL=np.linalg.inv(self.chol)
        self.points=solve_triangular(self.chol,raw-self.mean[:,None],lower=True)
        self.w=weights/weights.sum() if weights is not None else None
        neff=n if self.w is None else 1/(self.w@self.w)
        self.bw=neff**(-1/(dim+4))
        self.step=step; edge=np.arange(-9,9+step,step);self.start=edge[0]+step/2
        hist,_=np.histogramdd(self.points.T,bins=[edge]*dim,weights=self.w)
        if self.w is None:hist/=n
        self.grid=gaussian_filter(hist,self.bw/step,truncate=7,mode='constant')/step**dim
        self.norm=1/np.prod(np.diag(self.chol))
    def logprob(self,v,exact=False):
        x=self.iL@(np.atleast_1d(v)-self.mean)
        if not exact:
            px=map_coordinates(self.grid,((x-self.start)/self.step)[:,None],order=1,mode='constant')[0]
            return np.log(max(px*self.norm,1e-250))
        e=np.zeros(self.points.shape[1])
        for j in range(len(x)): e+=((self.points[j]-x[j])/self.bw)**2
        e=np.exp(-e/2)
        px=e.mean() if self.w is None else self.w@e
        return np.log(max(px*self.norm/(np.sqrt(2*np.pi)*self.bw)**len(x),1e-250))

def lslog(x,l,m,s):
    if x<=l:return -1e8
    return -.5*((np.log(x-l)-m)/s)**2-np.log((x-l)*s*np.sqrt(2*np.pi))

class Samples:
    def __init__(self,base,hashfile):
        import subprocess
        hashes=json.loads(hashfile.read_text())
        for rel,sha in hashes.items():
            p=base/rel
            assert subprocess.check_output(['git','hash-object',str(p)],text=True).strip()==sha
        self.bpar=np.loadtxt(base/'MontePython_cosmo_sampling/data/timedelay_6lenses/B1608_Dd_Ddt_params.dat')[2:]
        self.k={};self.j={}; self.counts={}
        for name,path in FILENAMES.items():
            raw=np.loadtxt(base/'h0licow_distance_chains'/path,skiprows=(0 if name=='HE0435' else 1),delimiter=',' if name in ('J1206','WFI2033') else None)
            self.counts[name]=len(raw);weights=None
            if name in ('PG1115','RXJ1131'): raw=raw[:,::-1]
            if name=='WFI2033':weights=raw[:,1];raw=raw[:,:1]
            if name=='HE0435':raw=raw[:,None]
            self.k[name]=Kernel(raw[:,:1].T,weights)
            self.j[name]=Kernel(raw.T) if raw.shape[1]>1 else self.k[name]
    def terms(self,ddt,dd,joint=False,exact=False):
        l,m,s,l2,m2,s2=self.bpar
        vals=[lslog(ddt[0],l,m,s)+(lslog(dd[0],l2,np.log(m2),s2) if joint else 0)]
        for j,(n,_,_) in enumerate(LENSES[1:],1):
            if joint and self.j[n] is not self.k[n]: vals.append(self.j[n].logprob([ddt[j],dd[j]],exact))
            else: vals.append(self.k[n].logprob(ddt[j],exact))
        return np.array(vals)

def shape(om,eta):
    r=background(ZZ,om,.05,eta)[0]
    return r[np.searchsorted(ZZ,Z)]

def alt(ref,gamma):
    return ref/(1+gamma*ref)

def distances(matrix,h0):
    rl,rs=matrix.T
    return SPEED/h0/(1/rl-1/rs), SPEED/h0*rl/(1+Z[:,0])

def fitted(lens,mat,joint,validate=True):
    def obj(h0):return -2*lens.terms(*distances(mat,h0),joint).sum()
    grid=np.linspace(50,100,51); best=grid[np.argmin([obj(h) for h in grid])]
    h=minimize_scalar(obj,bounds=(best-1,best+1),method='bounded',options={'xatol':3e-7}).x
    if validate:
        def direct(h0):
            return -2*lens.terms(*distances(mat,h0),joint,exact=True).sum()
        h=minimize_scalar(direct,bounds=(h-.2,h+.2),method='bounded',options={'xatol':1e-5}).x
    t=lens.terms(*distances(mat,h),joint,exact=validate)
    return h,-2*t.sum(),float(abs(-2*t.sum()-obj(h))),t

def designer(r,om,gamma,x0):
    z=np.linspace(0,1.789,451);b=.05;d=om-b
    def rhs(z,v):
        R,X=v;u=1+z;E=np.sqrt(om*u**3+1-om);s=1+gamma*R;g=E*s*s
        k2=3*om*u**3*s**4+4*gamma*u*E*s**3-3*(b+d*x0/X)*u**3
        return [1/E,np.sqrt(max(k2,0))/(u*g)]
    sol=solve_ivp(rhs,(0,z[-1]),[0,x0],t_eval=z,rtol=2e-11,atol=1e-13,dense_output=True)
    R,X=sol.y;u=1+z;E=np.sqrt(om*u**3+1-om);s=1+gamma*R;g=E*s*s
    dust=(b+d*x0/X)*u**3;K2=3*om*u**3*s**4+4*gamma*u*E*s**3-3*dust;U=g**2-dust-K2/6.
    # Independently integrate changed H and compare against the algebraic transformed distance.
    def directdistance(z):
        def change(t):
            rl=sol.sol(t)[0];h=np.sqrt(om*(1+t)**3+1-om);return 1/(h*(1+gamma*rl)**2)
        return quad(change,0,z,epsabs=1e-10)[0]
    rint=np.array([directdistance(x) for x in ZZ])
    d0,dd0=distances(r,72);d1,dd1=distances(rint[np.searchsorted(ZZ,Z)],72)
    return dict(gamma=gamma,X0=x0,mass_ratio_zmax=x0/X[-1],X_zmax=X[-1],H_ratio_zmax=g[-1]/E[-1],
                q0=-1+1.5*om+2*gamma,U_min_over_3M2H02=min(U),min_kinetic=K2.min(),
                max_time_delay_relerr=max(abs(d1/d0-1)),absolute_lens_distance_fraction=list(dd1/dd0-1))

def main():
    arg=argparse.ArgumentParser();arg.add_argument('repo',type=Path);a=arg.parse_args();folder=Path(__file__).parent
    lens=Samples(a.repo,folder/'chain-hashes.json');print(lens.counts,flush=True)
    train=list(csv.DictReader((folder/'desi_training.csv').open()));ref=shape(float(train[0]['Omega_m0']),0)
    cases=[('branch',float(row['eta']),shape(float(row['Omega_m0']),float(row['eta']))) for row in train]
    cases.extend(('projective',g,alt(ref,g)) for g in [-.35,-.2,-.1,0,.025,.05,.1,.2,.3,.5,.75,1.])
    results=[];base={}
    for case,p,mat in cases:
        for joint in [False,True]:
            hh,val,interp,terms=fitted(lens,mat,joint)
            if case=='branch' and p==0:base[joint]=(val,terms)
            row=[case,p,'dt+dd' if joint else 'dt',hh,val-base[joint][0],interp,*(-2*(terms-base[joint][1]))]
            results.append(row);print(row[:6],flush=True)
    with (folder/'lens-results.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['case','parameter','sample','H0_profile','delta_deviance','abs_kde_grid_error',*[n for n,_,_ in LENSES]]);w.writerows(results)
    ds=[designer(ref,float(train[0]['Omega_m0']),p,5) for p in [.05,.1,.2,.5]]
    (folder/'designer.json').write_text(json.dumps(ds,indent=2))
if __name__=='__main__':main()
