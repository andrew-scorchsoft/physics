from pde import *; from t3 import ax
import pickle,glob
from lin import M0
aa=lambda L:np.sqrt((L-1)*(L+3))/L**2
from scipy.optimize import curve_fit,brentq
# (A) approach of the smooth solution to the scale-invariant one: fit Phi_axis(R)
for fn in sorted(glob.glob('sm_D2_q2_*_a0.8*.pkl')):
    U,a,q,De,nz,ny,m,E=pickle.load(open(fn,'rb')); s=S2(nz,ny,De,q,m); ph=ax(s,U[6]); d=ph-ph[-1]
    R=s.R; k=(R>2e3)&(R<1e10); lr=np.log(R[k]); y=d[k]
    f=lambda x,A,B,g,w: np.exp(-g*(x-8))*(A*np.cos(w*(x-8))+B*np.sin(w*(x-8)))
    try: p,_=curve_fit(f,lr,y,p0=[-.05,.05,.5,.6],sigma=np.exp(-.5*(lr-8)),maxfev=20000); print(fn,'fit s = %.4f +- %.4f i'%(p[2],abs(p[3])),'npts',k.sum())
    except Exception as e: print(fn,e)
# (B) linear threshold on the smooth-profile bare background: smallest q^2 with a normalisable static mode
def qmin(a,De,nz=16,ny=26,m=3):
    s=S2(nz,ny,De,0.,m); U=s.dirvals(.1)
    for b in np.r_[np.arange(.2,a,.12),a]:
        r=s.solve(U,b); U=r[0]
    v=s.jets(U)[:,:,s.it]; z=s.Z[s.it]; h=1e-30; vc=v.astype(complex); n=s.M; L=np.zeros((n,n))
    for k in range(6):
        vc[k,6]+=1j*h; c=eqs(z,vc,0.,De)[0][6].imag/h; vc[k,6]-=1j*h; L[s.it]+=c[:,None]*s.ops[k][s.it]
    vc=v.astype(complex); vc[0,6]+=1j*h; W=(eqs(z,vc,1.,De)[0][6]-eqs(z,vc,0.,De)[0][6]).imag/h
    ii=s.it; L=L[np.ix_(ii,ii)]; w,V=sl.eig(L,-np.diag(W)); 
    o=np.argsort(np.where(np.isfinite(w)&(w.real>.1),w.real,1e9))[:3]
    lam=brentq(lambda x:aa(x)-a,1,1.37228); q1=np.sqrt(M0(lam,De)[0])/a; q2=np.sqrt(M0(lam,De)[0]+.25)/a
    print('De',De,'a',a,(nz,ny,m),'smooth-profile q from lowest discretised eigenvalues / q_W:',np.round(np.sqrt(w[o]+0j)/De,4),' far-region static %.4f BF %.4f'%(q1/De,q2/De),flush=True)
for a,De in ((.4,2),(.67,2),(.67,4),(.67,6),(.67,8)):
    for sz in ((14,20,3),(16,30,3),(16,30,5)): qmin(a,De,*sz)
