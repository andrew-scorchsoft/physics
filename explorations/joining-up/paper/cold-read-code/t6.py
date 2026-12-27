# least delay from a dark sky: min (2/pi) int_{2f<1} (1-sqrt(2f))/w^2  s.t. glow <= sky.  Kelley cutting planes, LP
import numpy as np
from scipy.optimize import linprog
hb=6.582e-16;hc=197.327e-9;G=(1.2209e28)**-2;Mpc=3.0857e24
def I(E):
    return np.where(E<60,7.877*E**-.29*np.exp(-E/41.13),.0259*(E/60)**-5.5+.504*(E/60)**-1.58+.0288*(E/60)**-1.05)
def solve(L,zmax=None,R=None,n=160):
    e=np.geomspace(1e4,1e10,n+1);E=np.sqrt(e[1:]*e[:-1]);dE=np.diff(e)
    sm=(hc/L)**2;pre=2*G*sm**2/(16*np.pi**3)*(1/197.327e-7)**3/hb   # photons per omega: pre*int_{w} f dE
    w=np.geomspace(3e3,1e8,160)       # sky fit used to 100 MeV; crude above 10 MeV
    if zmax:
        zz=(np.arange(40)+.5)/40*zmax;dz=zmax/40;c_H=299792/70.*Mpc
        path=[(z,c_H*dz/np.sqrt(.3*(1+z)**3+.7)) for z in zz]
        # I_E(w)=1/4pi int c dz/H  eps(w(1+z)) comoving; intensity E*dN/dE: w * n(w(1+z)) 
    else: path=[(0,R*Mpc)]
    A=np.zeros((len(w),n))
    for z,l in path:
        lo=np.clip((e[1:][None]-np.maximum(e[:-1][None],(w*(1+z))[:,None])),0,None)
        A+=w[:,None]*pre*l/(4*np.pi)*lo
    b=I(w/1e3)
    # u=2f in[0,1]; maximise sum c_i t_i, t_i<=sqrt(u_i) by tangents
    c=(1/e[:-1]-1/e[1:]);S=1/c.max()
    cuts=np.geomspace(1e-14,1,140)
    Au=[];bu=[];rows=[]
    from scipy.sparse import lil_matrix,vstack,csr_matrix,hstack,identity
    M=[hstack([csr_matrix(A/2/b[:,None]),csr_matrix((len(w),n))])];B=[np.ones(len(w))]
    for u0 in cuts: M.append(hstack([-identity(n)*(.5/np.sqrt(u0)),identity(n)]));B.append(np.full(n,.5*np.sqrt(u0)))
    r=linprog(np.r_[np.zeros(n),-c*S],A_ub=vstack(M).tocsr(),b_ub=np.concatenate(B),bounds=[(0,1)]*(2*n),method='highs')
    return 2/np.pi*hb*(c.sum()+r.fun/S),r.status
for L in(40e-6,52e-6): print(L,'z<1',solve(L,zmax=1),' 100Mpc',solve(L,R=100))
