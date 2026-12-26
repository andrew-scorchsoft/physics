"""Independent real-space check: N_m = 2 m 2pi G drho drho c c Int r r' dr dr' Int dD cos(mD) Int dz dz' V(R)"""
import sys;sys.path.insert(0,sys.argv[1])
from model import *; import time
from scipy.special import expn
P=Pattern()
def phi(kind,x):
    R=np.sqrt(x)
    if kind=='N': return 1/R
    if kind[0]=='Y': return np.exp(-R/kind[1])/R
    a=.914/kind[1]; # deviation potential from E2 closed form
    return sum(c*expn(2,n*a*R) for n,c in((1,-3),(2,3),(3,-1)))/R
def brute(m,s,kind,h=.05,nd=3000,cut=3.):
    g=GEO[120 if m==120 else 18]; N=g['N']; l=m/N; amp=[]
    for q in 'pa':
        r0,r1=g['r'+q]; b=np.radians(g['b'+q]); amp.append((g['m'+q]/(g['t'+q]*N*b/2*(r1**2-r0**2))-RHOG)*np.sin(m*b/2)/(np.pi*l))
    x3,w3=np.polynomial.legendre.leggauss(4)
    def nodes(r0,r1):
        n=int(np.ceil((r1-r0)/(4*h))); e=np.linspace(r0,r1,n+1); hh=(e[1]-e[0])/2
        return ((e[:-1]+hh)[:,None]+hh*x3).ravel(),np.tile(w3*hh,n)
    rp,wp=nodes(*g['rp']); ra,wa=nodes(*g['ra'])
    dmax=min(np.pi,cut/g['rp'][0]*2.5); # truncated window with smooth taper avoided: use full circle, graded only by uniform grid
    D=np.arange(nd)*(2*np.pi/6)/nd # placeholder
    # full circle uniform trapezoid (spectrally accurate for periodic integrand); need step*r << s
    nn=int(2*np.pi*g['rp'][1]/(s*nd_step)); th=np.arange(nn//2+1)*2*np.pi/nn; wt=np.full(len(th),2*2*np.pi/nn); wt[0]/=2
    if nn%2==0: wt[-1]/=2
    c=np.cos(m*th)*wt; sh=4*np.sin(th/2)**2
    x2,w2=np.polynomial.legendre.leggauss(2); tot=0
    zz=[(s+g['tp']*(1+a)/2+g['ta']*(1+b)/2,wa_*wb_*g['tp']*g['ta']/4) for a,wa_ in zip(x2,w2) for b,wb_ in zip(x2,w2)]
    for r,w in zip(rp,wp):
        k=np.abs(ra-r)<cut; q=ra[k]
        for z,wz in zz:
            v=phi(kind,((q-r)**2)[:,None]+(r*q)[:,None]*sh+z*z)
            tot+=w*wz*r*np.sum(wa[k]*q*(v@c))
    return 2*m*2*np.pi*G*1e-3*1e15*amp[0]*amp[1]*tot
nd_step=.6
for q in GEO.values(): q['dp']=q['da']=0.
for m,s,kind,h in [(120,.3,'N',.1),(120,.15,'N',.07),(120,.1,'F.1',.07)]:
    t=time.time(); kk=('F',float(kind[1:])) if kind[0]=='F' else kind
    b=brute(m,s,kk,h); a=P.torque(m,[s],newton() if kind=='N' else fat(kk[1]),0.)[0][0]
    print(m,s,kind,'brute %.6f  FB %.6f ratio %.5f'%(b,a,b/a),round(time.time()-t,1),flush=True)
