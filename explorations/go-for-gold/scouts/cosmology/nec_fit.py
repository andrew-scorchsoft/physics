"""Best fit over ALL dark energy densities that never grow with time (w>=-1, any shape),
versus LCDM, w0wa and unrestricted step densities. Usage: python nec_fit.py DATA_DIR
DATA_DIR holds desi_gaussian_bao_ALL_GCcomb_{mean,cov}.txt and a clone of CobayaSampler/sn_data."""
import sys, numpy as np
from scipy.optimize import least_squares
import camb
D=sys.argv[1]; c=299792.458
# --- early-universe quantities from CAMB, log-linear around Planck
def der(b,bc):
    p=camb.set_params(H0=67.4,ombh2=b,omch2=bc-b,mnu=0.06,omk=0,tau=0.054)
    d=camb.get_background(p).get_derived_params(); return np.array([d['zstar'],d['rstar'],d['rdrag']])
b0,m0=0.0223,0.1421
E0=np.log(der(b0,m0)); eb=(np.log(der(b0*1.01,m0))-np.log(der(b0*.99,m0)))/np.log(1.01/.99)
em=(np.log(der(b0,m0*1.01))-np.log(der(b0,m0*.99)))/np.log(1.01/.99)
early=lambda b,m: np.exp(E0+eb*np.log(b/b0)+em*np.log(m/m0))
pn=camb.set_params(H0=67.4,ombh2=b0,omch2=m0-b0,mnu=0.06,omk=0); 
zz=np.concatenate([[0],np.geomspace(1e-3,1200,600)]); a=1/(1+zz)
dens=camb.get_background(pn).get_background_densities(a,['photon','neutrino','nu'])
conv=(0.674**2)/camb.get_background(pn).get_background_densities(1.0,['tot'])['tot'][0]
radnu=(dens['photon']+dens['neutrino']+dens['nu'])*conv/a**4      # h^2 units
RN=lambda z: np.interp(z,zz,radnu*a**4)*(1+z)**4
# --- grid and quadrature
edges=np.concatenate([np.linspace(0,2.5,51),np.geomspace(3.5,1101,41)*1.0-1])  # z edges
zs_cap=1100.
xg,wg=np.polynomial.legendre.leggauss(6)
lo,hi=edges[:-1],edges[1:]
Z=((hi+lo)/2)[:,None]+((hi-lo)/2)[:,None]*xg; W=((hi-lo)/2)[:,None]*wg
RNZ=RN(Z); nb=len(lo)
def DM(z,f,m):
    """comoving distance (Mpc) for step density f (per bin); returns D and dD/df, dD/dm"""
    z=np.atleast_1d(z); H2=m*(1+Z)**3+RNZ+f[:,None]
    if (H2<=0).any(): raise ValueError
    s=H2**-.5; I=(W*s).sum(1)*c/100; k=(W*-.5*s**3).sum(1)*c/100; km=(W*-.5*s**3*(1+Z)**3).sum(1)*c/100
    j=np.clip(np.searchsorted(edges,z,side='right')-1,0,nb-1)
    cum=np.r_[0,np.cumsum(I)]; cm=np.r_[0,np.cumsum(km)]
    h=(z-lo[j])/2; x=lo[j][:,None]+h[:,None]*(1+xg); w=h[:,None]*wg
    s2=(m*(1+x)**3+RN(x)+f[j][:,None])**-.5
    d=cum[j]+(w*s2).sum(1)*c/100
    J=np.where(np.arange(nb)[None]<j[:,None],k[None],0.); J[np.arange(len(z)),j]=(w*-.5*s2**3).sum(1)*c/100
    dm=cm[j]+(w*-.5*s2**3*(1+x)**3).sum(1)*c/100
    return d,J,dm
def DH(z,f,m):
    z=np.atleast_1d(z); j=np.searchsorted(edges,z,side='right')-1
    H2=m*(1+z)**3+RN(z)+f[j]; d=c/100*H2**-.5; J=np.zeros((len(z),nb)); J[np.arange(len(z)),j]=-.5*c/100*H2**-1.5
    return d,J,-.5*c/100*H2**-1.5*(1+z)**3
# --- data
rows=[l.split() for l in open(D+'/desi_gaussian_bao_ALL_GCcomb_mean.txt') if l[0]!='#']
zb=np.array([float(r[0]) for r in rows]); yb=np.array([float(r[1]) for r in rows]); tb=[r[2][:2] for r in rows]
Cb=np.loadtxt(D+'/desi_gaussian_bao_ALL_GCcomb_cov.txt'); Lb=np.linalg.inv(np.linalg.cholesky(Cb))
yc=np.array([0.01041,0.02223,0.14208]); Cc=1e-9*np.array([[.006621,.12444,-1.1929],[.12444,21.344,-94.001],[-1.1929,-94.001,1488.4]])
Lc=np.linalg.inv(np.linalg.cholesky(Cc))
def load_sn(name):
    if name=='none': return None
    if name=='PP':
        L=open(D+'/sn_data/PantheonPlus/Pantheon+SH0ES.dat').readlines(); h=L[0].split(); T=np.array([l.split() for l in L[1:]])
        g=lambda k:T[:,h.index(k)].astype(float); C=np.loadtxt(D+'/sn_data/PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov',skiprows=1); n=len(T); C=C.reshape(n,n)
        s=(g('zHD')>.01); z,zh,mu=g('zHD')[s],g('zHEL')[s],g('m_b_corr')[s]; P=np.linalg.inv(C[np.ix_(s,s)])
    if name=='Union3':
        T=np.array([l.split()[1:5] for l in open(D+'/sn_data/Union3/lcparam_full.txt') if l[0]!='#'],float); z,zh,mu=T[:,0],T[:,1],T[:,3]
        C=np.loadtxt(D+'/sn_data/Union3/mag_covmat.txt',skiprows=1).reshape(len(z),len(z)); P=np.linalg.inv(C)
    if name=='Dovekie':
        T=np.genfromtxt(D+'/sn_data/DES-Dovekie/DES-Dovekie_HD.csv',delimiter=',',names=True); z,zh,mu=T['zHD'],T['zHEL'],T['MU']; n=len(z)
        v=np.load(D+'/sn_data/DES-Dovekie/covtot_inv_000.npz')['cov']; P=np.zeros((n,n)); iu=np.triu_indices(n); P[iu]=v; P=P+P.T-np.diag(np.diag(P))
    o=np.ones(len(z)); Po=P@o; P=P-np.outer(Po,Po)/(o@Po)
    w,V=np.linalg.eigh(P); k=w>1e-9*w.max(); S=(V[:,k]*np.sqrt(w[k])).T
    # compress: distances enter through mu(z); keep full whitening but project on smooth basis
    return z,zh,mu,S
def resid(f,b,m,sn,nobao=None,jac=False,scale=None):
    zst,rst,rd=early(b,m)
    dM,JM,mM=DM(zb,f,m); dH,JH,mH=DH(zb,f,m)
    v=np.zeros(len(zb)); J=np.zeros((len(zb),nb+2))
    for i,t in enumerate(tb):
        if t=='DM': v[i]=dM[i]; J[i,:nb]=JM[i]; J[i,nb+1]=mM[i]
        elif t=='DH': v[i]=dH[i]; J[i,:nb]=JH[i]; J[i,nb+1]=mH[i]
        else:
            v[i]=(zb[i]*dM[i]**2*dH[i])**(1/3); J[i,:nb]=v[i]*(2*JM[i]/dM[i]+JH[i]/dH[i])/3; J[i,nb+1]=v[i]*(2*mM[i]/dM[i]+mH[i]/dH[i])/3
    v/=rd; J/=rd; J[:,nb]-=v*eb[2]/b; J[:,nb+1]-=v*em[2]/m
    out=[Lb@(v-yb)]; Jo=[Lb@J]
    # last-scattering distance: scale the final bin analytically
    ds,Js,ms=DM(min(zst,1100-1e-6),f,m); th=rst/ds[0]
    Jt=np.zeros((3,nb+2)); Jt[0,:nb]=-th*Js[0]/ds[0]; Jt[0,nb]=th*eb[1]/b; Jt[0,nb+1]=th*(em[1]/m-ms[0]/ds[0]); Jt[1,nb]=1; Jt[2,nb+1]=1
    out.append(Lc@(np.array([th,b,m])-yc)); Jo.append(Lc@Jt)
    if sn is not None:
        z,zh,mu,S=sn; d,Jd,md=DM(z,f,m); k=5/np.log(10)
        out.append(S@(k*np.log(d*(1+zh))-mu)); JJ=np.zeros((len(z),nb+2)); JJ[:,:nb]=k*Jd/d[:,None]; JJ[:,nb+1]=k*md/d; Jo.append(S@JJ)
    return np.concatenate(out),np.vstack(Jo)
def split(r): return [float((r[:13]**2).sum()),float((r[13:16]**2).sum()),float((r[16:]**2).sum())]
CUM=np.tril(np.ones((nb,nb)))     # f_j = sum_{i<=j} s_i ; s_0 free, s_i>=0 => rho never grows with time
def fit(kind,sn,starts=3,seed=0):
    rng=np.random.default_rng(seed); zmid=(lo+hi)/2; best=None
    if kind in('NEC','ANTI'):
        sg=1 if kind=='NEC' else -1
        T=np.zeros((nb+2,nb+2)); T[:nb,:nb]=CUM*np.r_[1,sg*np.ones(nb-1)]; T[nb,nb]=T[nb+1,nb+1]=1
        lb=np.r_[-np.inf,np.zeros(nb-1),.02,.12]; ub=np.r_[np.inf,np.full(nb-1,np.inf),.025,.16]
        for s in range(starts):
            p0=np.r_[.31,np.full(nb-1,1e-6)*(1 if s==0 else 0)+(rng.exponential(.003,nb-1)*(s>0) if sg>0 else 1e-6),yc[1],yc[2]]
            def F(p):
                try: return resid((T@p)[:nb],p[nb],p[nb+1],sn)
                except ValueError: return np.full(16+(0 if sn is None else len(sn[3])),1e4),np.zeros((16+(0 if sn is None else len(sn[3])),nb+2))
            r=least_squares(lambda p:F(p)[0],p0,jac=lambda p:F(p)[1]@T,bounds=(lb,ub),x_scale=np.r_[.3,np.full(nb-1,.01),1e-4,1e-3],ftol=1e-12,xtol=1e-12,gtol=1e-10,max_nfev=400)
            if best is None or r.cost<best[0]: best=(r.cost,(T@r.x),r.fun)
    else:
        def f_of(q):
            if kind=='LCDM': return np.full(nb,q[0])
            a=1/(1+zmid); return q[0]*a**(-3*(1+q[1]+q[2]))*np.exp(-3*q[2]*(1-a))
        n=1 if kind=='LCDM' else 3; p0=[.31]+([-0.9,-.3] if n==3 else [])+[yc[1],yc[2]]
        r=least_squares(lambda q:resid(f_of(q),q[-2],q[-1],sn)[0],p0,x_scale=[.3]+([.1,.3] if n==3 else [])+[1e-4,1e-3],ftol=1e-12,xtol=1e-12)
        best=(r.cost,np.r_[f_of(r.x),r.x[-2:]],r.fun,r.x)
    return best
if __name__=='__main__':
    for name in ['none','PP','Union3','Dovekie']:
        sn=load_sn(name); ref=None
        for kind in ['LCDM','w0wa','NEC']:
            b=fit(kind,sn); ch=2*b[0]; ref=ch if ref is None else ref
            print(f'{name:8s} {kind:5s} chi2={ch:9.3f} dchi2={ch-ref:7.3f} [bao,cmb,sn]={np.round(split(b[2]),2)} wb={b[1][nb]:.5f} wbc={b[1][nb+1]:.5f}',np.round(b[3],3) if len(b)>3 else '',flush=True)
            if kind=='NEC':
                f=b[1][:nb]; st=[(round(float(lo[i]),2),round(float(f[i]-f[i-1]),4)) for i in range(1,nb) if f[i]-f[i-1]>1e-4]; print('   steps',f[0].round(4),st[:14])
