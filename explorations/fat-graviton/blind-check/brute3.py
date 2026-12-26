"""Real-space check: potential from direct quadrature of the FORCE law; torque by a 5-D sum over both patterns
(no Hankel/Bessel). Second, fully force-based check: torque = r x F summed directly."""
import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fat3 import *
from scipy.integrate import quad as iq
for L in(.05,.1): 
    a=L/C0
    for r in(.03,.1): print('dV check',L,r,-v(r/a)/a, -iq(lambda x:np.exp(-(x/a)**3)/x**2,r,np.inf if 0 else 4*a+r)[0])
NZ=9
def geom(m,h):
    g=GEO[120 if m==120 else 18];N=g['N'];l=m/N;amp=[]
    for q in 'pa':
        r0,r1=g['r'+q];b=np.radians(g['b'+q]);amp.append((g['m'+q]/(g['t'+q]*N*b/2*(r1**2-r0**2))-RHOG)*np.sin(m*b/2)/(np.pi*l))
    nd=lambda q:quad(np.linspace(*g['r'+q],int(np.ceil((g['r'+q][1]-g['r'+q][0])/(4*h)))+1),4)
    return g,2*np.pi*G*1e12*amp[0]*amp[1],nd('p'),nd('a')
def brute(m,s,L,h=.03,mode='F',cut=3.):
    """mode F: tangential force component r_a sin(th)*F(R)/R, projected on sin(m th); deviation force only"""
    a=L/C0; g,pref,(rp,wp),(ra,wa)=geom(m,h); cut=min(cut,3.4*a); step=min(s,a)/3/g['rp'][1]
    nn=int(2*np.pi/step); th=np.arange(-int(3.5*a/g['rp'][0]/step)-2,int(3.5*a/g['rp'][0]/step)+3)*2*np.pi/nn; dt=2*np.pi/nn
    x2,w2=np.polynomial.legendre.leggauss(NZ); tot=0
    zz=[(s+g['tp']*(1+p)/2+g['ta']*(1+q)/2,u*w*g['tp']*g['ta']/4) for p,u in zip(x2,w2) for q,w in zip(x2,w2)]
    sh=4*np.sin(th/2)**2
    for r,w in zip(rp,wp):
        k=np.abs(ra-r)<cut; q=ra[k]
        for z,wz in zz:
            R2=((q-r)**2)[:,None]+(r*q)[:,None]*sh+z*z; R=np.sqrt(R2)
            # torque about axis = r q sin(th) F(R)/R ; deviation F = -e^{-(R/a)^3}/R^2
            t=(r*q)[:,None]*np.sin(th)*np.exp(-(R/a)**3)/(R2*R)
            tot+=w*wz*r*np.sum(wa[k]*q*(t@np.sin(m*th)))*dt
    return -2*pref*tot
if __name__=='__main__':
    for q in GEO.values(): q['dp']=q['da']=0.
    P.cache.clear()
    for m,s,L,h in[(120,.05,.06,.012),(120,.055,.1,.02),(120,.1,.1,.02),(18,.06,.1,.02),(54,.06,.1,.02),(120,.06,.25,.03),(18,.06,.25,.03)]:
        t=time.time(); b=brute(m,s,L,h); f=fat3_torque(m,s,L)[0]; n=P.torque(m,[s],newton())[0][0]
        print('%dw s=%g L=%g um  real-space %.7f  FB %.7f  ratio %.5f  dN/N %.5f  %.1fs'%(m,s*1e3,L*1e3,b,f,b/f,f/n,time.time()-t),flush=True)
