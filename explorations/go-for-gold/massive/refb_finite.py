"""Finite-s0 test of the exclusion (m=1), not leading order. Dispersive side: exact kernels (s-2-q^2/2)^-(N+1), exact Wigner d^J_{mu mu}(theta), all J, s0<=s<infinity,
separate s- and u-channel measures. The rotation of helicities by s-u crossing (sin chi=2q/s) is bounded by |f_{hh'}|<=(f_hh+f_h'h')/2 and added as a penalty.
Low-energy side: exact sum rules (exact.log, checked here by refb_growth/refb_amp). a_3 rule included. Unknown functions phi_h=(1-u)^2 poly(u)."""
import os;os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np,sys;from scipy.optimize import linprog;from scipy.special import eval_jacobi,j1,j0
from numpy.polynomial import chebyshev as Ch
K=11;NQ=260;_u,_w=np.polynomial.legendre.leggauss(NQ);U=(_u+1)/2;W=_w/2
BAS=np.array([(1-U)**2*Ch.chebval(2*U-1,np.eye(K)[k]) for k in range(K)]);AT0=np.array([(-1.)**k for k in range(K)]);LG=np.array([(W*(b-a)/U).sum() for b,a in zip(BAS,AT0)])
H=['00','10','11','20','21','22'];ix={h:i for i,h in enumerate(H)};C6=6**.5/2
# measures: r_(a,b): total helicity difference in its own channel
MEAS=[(0,0),(1,0),(1,1),(1,-1),(2,0),(2,1),(2,-1),(2,2),(2,-2)]
def can(a,b): a,b=(a,b) if abs(a)>=abs(b) else (b,a); return (-a,-b) if a<0 or (a==0 and b<0) else (a,b)
def dJ(J,mu,z):
    if J.max()>2e4: return j0(np.outer(J[:,0]+.5,np.arccos(z)))*(J>=mu)      # plain J0, error <1e-3 there
    return ((1+z)/2)**mu*eval_jacobi(np.maximum(J-mu,0),0,2*mu,z)*(J>=mu)
def rows(s,q1,s0,bmax=300.,fine=1):
    """matrix R[meas][func block] (nJ, 7K): value of the functional on one unit of partial wave (s,J) in each measure; block 6 = a_3 functional psi; plus leak magnitudes matrices"""
    q=q1*U;z=1-2*q*q/(s-4);J=np.unique(np.round(np.concatenate([np.arange(0,12),np.arange(0,45,.3/fine)*np.sqrt(s)/q1/2,np.arange(45,100,.8/fine)*np.sqrt(s)/q1/2,np.arange(100,bmax,1.3/fine)*np.sqrt(s)/q1/2])))[:,None]
    ker=(s0/(s-2-q*q/2))**3;k3=ker*s0/(s-2-q*q/2)
    D={mu:(dJ(J,mu,z)*W*U*ker)@BAS.T for mu in range(5)};E={mu:(dJ(J,mu,z)*W*U*k3)@BAS.T for mu in(0,2)}
    b=(2*J+1)/np.sqrt(s-4);LK=(j1(b*q)*W*U*ker*(2*q/s))@BAS.T      # one unit of leak
    n=7*K;R={m_:np.zeros((len(J),n)) for m_ in MEAS};sl=lambda h:slice(ix[h]*K,(ix[h]+1)*K);ps=slice(6*K,7*K)
    R[0,0][:,sl('00')]=2*D[0];R[1,0][:,sl('10')]=2*D[1];R[2,0][:,sl('20')]=2*D[2]
    R[1,1][:,sl('11')]=D[0];R[1,-1][:,sl('11')]=D[2];R[1,1][:,ps]=E[0];R[1,-1][:,ps]=-E[2]
    R[2,1][:,sl('21')]=D[1];R[2,-1][:,sl('21')]=D[3];R[2,2][:,sl('22')]=D[0];R[2,-2][:,sl('22')]=D[4]
    mask={m_:(J[:,0]>=abs(m_[0]-m_[1])) for m_ in MEAS};return J[:,0],b[:,0],R,LK,mask
def leakweights():
    """W[meas][func] : sum over leg rotations of coefficient/2"""
    L=np.zeros((9,6));cf=lambda m0,d:np.sqrt(6-m0*(m0+d))/2
    for h,(a,b) in zip(H,[(0,0),(1,0),(1,-1),(2,0),(2,-1),(2,-2)]):
        for d in(1,-1):
            for leg in(0,1):
                m0=(a,b)[leg]
                if abs(m0+d)>2: continue
                n=(a+d,b) if leg==0 else (a,b+d);c=2*cf(m0,d)/2          # x2 for in and out leg, 1/2 from Cauchy-Schwarz
                L[MEAS.index(can(a,b)),ix[h]]+=c;L[MEAS.index(can(*n)),ix[h]]+=c
    return L
LW=leakweights()
def low(T,x,log,bm,s0):
    """low-energy action, split into constant and beta_+ parts; normalised by s0^3 like the kernels -> a_2 action, a_3 action times s0"""
    c3=(1-bm/3)/4;d0,d1=-(1.5-bm)/48,-1/96.;Q=x*(1-x);q1=T**.5;q=q1*U;A,Bv,Cv=1+x-6*c3,(1+4*x-12*c3)/4,2*x-1
    P=dict(zip(H,(A*A,A*Bv,Bv*Bv,Cv*A,Cv*Bv,Cv*Cv)));dt=4*c3-1
    c=lambda d:dict(zip(H,((-2/9*(180*c3**2-102*c3+11)+32/3*d,(36*c3**2-4*c3*x+x)/6+32/3*d),((-432*c3**2+48*c3*x+288*c3-12*x-17)/48+8*d,(144*c3**2+24*c3+1)/96+4*d),
        (-(192*c3**2-120*c3+11)/16+6*d,9*dt**2/64),((12*c3*x-6*c3-3*x+2)/3,0.),(0.,0.),(0.,0.))))
    act=lambda f:BAS@(W*U*f);out=[]
    for d in(d0,None):
        v=np.zeros(7*K)
        for h in H:
            a,b=c(d0)[h] if d is not None else np.array(c(d0+d1)[h])-np.array(c(d0)[h]);r=a*act(1+0*U)-b*act(q*q)
            if d is not None: r=r+P[h]*act(1/(1+q*q))+Q/T*(AT0*(log+np.log(q1/2)+np.euler_gamma)+LG)
            v[ix[h]*K:(ix[h]+1)*K]=r
        if d is not None: v[6*K:]=-s0*bm**2/96*act(1+0*U)
        out.append(v)
    return out
SG=[1.,1.004,1.008,1.012,1.02,1.03,1.05,1.08,1.12,1.2,1.35,1.6,2.,3.,6.,20.,80.]
_c={}
def table(T,s0,bmax=300.):
    """all constraint rows (every s of SG, J step <=0.3 in b*q1 up to 45), stacked per measure, plus leak matrices"""
    if (T,s0) in _c: return _c[T,s0]
    q1=T**.5;G=[];LL=[];who=[];M=[]
    for k in SG:
        s=s0*k;J,b,R,LK,mask=rows(s,q1,s0,bmax);sc=((1+b*q1)*k)**3
        for j,m_ in enumerate(MEAS): g=mask[m_];G.append((R[m_]*sc[:,None])[g]);LL.append((LK*sc[:,None])[g]);M+=[j]*g.sum();who+=[(k,m_,int(a),round(float(c*q1),1)) for a,c in zip(J[g],b[g])]
        if k==1.: nrm=np.concatenate([R[m_][:,i*K:(i+1)*K].T@np.gradient(b*q1) for i,m_ in enumerate([(0,0),(1,0),(1,1),(2,0),(2,1),(2,2)])]+[np.zeros(K)])
    _c[T,s0]=np.vstack(G),np.vstack(LL),np.array(M),who,nrm;return _c[T,s0]
def leak(LL,M,y,on=1.):
    lk=np.abs(LL@y[:6*K].reshape(6,K).T);lk[:,2]+=np.abs(LL@y[6*K:]);return on*(LW[M]*lk).sum(1)
def solve(T,s0,x,log,bm,rounds=40,slack=.01,on=1.,verbose=0,bplus=None):
    """cutting planes: minimise the low-energy action subject to functional - leak >= 0 on every row. Returns (total, worst row margin, y); total<0 with margin>=0 = excluded"""
    G,LL,M,who,nrm=table(T,s0);v,vb=low(T,x,log,bm,s0);n=7*K;pen=np.zeros(len(G));act=np.zeros(len(G),bool);act[::7]=True
    Ae=[nrm,vb];be=[1.,0.]
    if bplus is not None: Ae=[nrm];be=[1.];v=v+bplus*vb
    for it in range(rounds):
        r=linprog(v,A_ub=-G[act],b_ub=-(pen+slack)[act],A_eq=np.array(Ae),b_eq=be,bounds=[(-1e5,1e5)]*n,method='highs')
        if r.status: return np.nan,np.nan,None
        y=r.x;lk=leak(LL,M,y,on);mar=G@y-lk;bad=mar<0
        if verbose: print("   round",it,"rows",act.sum(),"total %.4f"%r.fun,"violated",bad.sum(),"worst %.1e"%mar.min(),who[int(mar.argmin())],flush=True)
        if not bad.any(): break
        pen=np.where(act|bad,np.maximum(.5*pen,lk*1.02),pen);act|=bad
    return r.fun,mar.min(),y
if __name__=="__main__":
    import time;t0=time.time();a=[float(z) for z in sys.argv[1:]] or [400,16000,.5,140,0.];r=solve(*a,verbose=1);print(a,"total %.4f margin %.1e"%r[:2],"%.0fs"%(time.time()-t0))
