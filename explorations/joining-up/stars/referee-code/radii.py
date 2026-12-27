"""Least radius at a given mass, own solver and free search. Nuclear matter: SLy piecewise fit (Read et al. 0812.2163, constants as in the repo's caps.py)
trusted to nt x saturation, then any eps(p) with dp/deps<=s and p<=eps/cap (cap=3 or 0). Units: 1e15 g/cm^3, 36.697 km, 24.852 suns."""
import numpy as np, sys
from scipy.optimize import brentq
from star import star
from search_core import cma
KM=36.697; MS=KM/1.476625; NS=.265686
def nuclear(rho_m,n=100):
    l1,g1,g2,g3=34.384,3.005,2.988,2.851; C2=8.98755e20; K=[6.80110e-9,1.06186e-6,5.32697e1,3.99874e-8];G=[1.58425,1.28733,.62223,1.35692];b=[2.44034e7,3.78358e11,2.62780e12]
    K1=10**l1/C2/10**(14.7*g1); b.append((K[3]/K1)**(1/(g1-G[3]))); K.append(K1); G.append(g1); b.append(10**14.7); K.append(K1*10**(14.7*(g1-g2))); G.append(g2)
    a=[0.]
    for i in range(5): a.append(a[-1]+K[i]*b[i]**(G[i]-1)/(G[i]-1)-K[i+1]*b[i]**(G[i+1]-1)/(G[i+1]-1))
    r=np.geomspace(1e7,rho_m*1e15,n); i=np.searchsorted(b,r); K,G,a=map(np.array,(K,G,a)); p=K[i]*r**G[i]; e=(1+a[i])*r+p/(G[i]-1); p[0]=0; return p/1e15,e/1e15
def build(p0,e0,pc,dp,J,S,s,cap,sub):
    "nuclear table, then layers starting at p0[-1]*..., jumps J, slopes 1/s+S; in units of pc"
    k=np.diff(e0)/np.diff(p0); P=np.r_[p0[:-1],p0[-1]+np.r_[0,dp]*(pc-p0[-1]),pc]/pc; Jm=np.zeros(len(P)-1); Sm=np.zeros(len(P)-1); m=len(k); Jm[0]=e0[0]/pc; Sm[:m]=k-1
    Jm[m:]=np.asarray(J)/pc; Sm[m:]=1/s-1+np.asarray(S); o=star(P,Jm,Sm,cap,sub)
    if o: o['Mp']=o['M']/np.sqrt(pc)*MS; o['Rp']=o['R']/np.sqrt(pc)*KM
    return o
def family(nt,s,cap,M,sub=6):
    p0,e0=nuclear(nt*NS)
    def last(J):                                           # last stable star of the one-jump family
        g=np.geomspace(p0[-1]*1.01,300,90); ok=[(lambda o:bool(o and o['dN']>0 and o['nodes']==0))(build(p0,e0,x,[],[J],[0.],s,cap,3)) for x in g]
        i=max(i for i in range(89) if ok[i] and not ok[i+1]); x=brentq(lambda x:build(p0,e0,x,[],[J],[0.],s,cap,sub)['dN'],g[i],g[i+1]); return x,build(p0,e0,x,[],[J],[0.],s,cap,sub)
    J=np.exp(brentq(lambda l:last(np.exp(l))[1]['Mp']-M,np.log(.02),np.log(8))); return J,*last(J)
if __name__=='__main__':
    nt=float(sys.argv[1]); s=eval(sys.argv[2]); cap=float(sys.argv[3]); M=float(sys.argv[4]); it=int(sys.argv[5])
    J,x,o=family(nt,s,cap,M); print('nt %.2g s %.3f cap %g M %.3f: one jump then stiffest: R %.4f km (jump %.3f, pc %.3f, C %.4f)'%(nt,s,cap,M,o['Rp'],J,x,o['C']),flush=True)
    p0,e0=nuclear(nt*NS); rng=np.random.default_rng(0)
    for run in range(2):
        n=8; dp=np.sort(np.r_[10**rng.uniform(-4,-1,3),rng.uniform(.1,1,n-4)])
        f=lambda v:(lambda a:50. if a is None else a['Rp']+30*abs(a['Mp']-M)+100*max(0,-a['dN'])+100*max(0,a['xi'])+10*a['nodes'])(build(p0,e0,np.exp(v[0]),dp,v[1:n+1]**2,v[n+1:]**2,s,cap,2))
        b,v=cma(f,np.r_[np.log(x)+rng.normal()*.5,rng.uniform(0,.6,2*n)],.3,it,rng); a=build(p0,e0,np.exp(v[0]),dp,v[1:n+1]**2,v[n+1:]**2,s,cap,6)
        print('   free search, 8 layers: R %.4f M %.4f dN %.1e nodes %d p/eps %.3f'%(a['Rp'],a['Mp'],a['dN'],a['nodes'],a['pe']),flush=True)
