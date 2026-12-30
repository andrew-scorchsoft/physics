"""Flavour-proof floor on the SU(5)-type gauge boson mass (tree level, dimension six).
Rates: Gamma = m/(32 pi) (1-mM^2/m^2)^2 (g^2/MX^2)^2 A^2 W0^2 |c|^2, W0 from arXiv:2111.01608 Table VIII,
c's from hep-ph/0410198 eq (3) with k2=0.  Limits: PDG 2026.  Minimises, over all flavour matrices,
the mass needed to satisfy every channel at once.  Usage: python su5_floor.py [now|hk]"""
import sys, numpy as np
from scipy.optimize import minimize
from scipy.stats import unitary_group
s12,s23,s13,d=0.22501,0.04183,0.003732,1.147
c12,c23,c13=[np.sqrt(1-s*s) for s in(s12,s23,s13)]; e=np.exp(1j*d)
V=np.array([[c12*c13,s12*c13,s13/e],[-s12*c23-c12*s23*s13*e,c12*c23-s12*s23*s13*e,s23*c13],[s12*s23-c12*c23*s13*e,-c12*s23-s12*c23*s13*e,c23*c13]])
HB=6.582e-25; YR=3.156e7; A=2.03*1.25; aG=1/40.; g2=4*np.pi*aG
mp,mn=.93827,.93957; mK0,mKp,mpi,me=.4976,.4937,.1380,.5479
W=dict(pi=.159,K0=.0854,Kus=.0398,Kud=.109,Kds=.0443)
def pre(m,mm): return m/(32*np.pi)*(1-mm**2/m**2)**2*(g2*A)**2/(1e14)**4   # MX=1e14
LIM={'now':dict(pe=24e33,pm=16e33,ke=1.0e33,km=4.5e33,pinu=.39e33,npi=1.1e33,kpnu=5.9e33,nk=.78e33,npe=5.3e33,npm=3.5e33),}
def ratios(x,V2,V3,L):
    y=x@V; w=V2[:2]@V[0].conj()              # w_a=(V2 V^dag)_{a1}
    cR=x[0]*V2[:2,:2]+np.outer(w,y[:2])      # [lepton a, down b]
    cL=x[0]*V3[:2,:2].T
    S=abs(cR)**2+abs(cL)**2
    y1,y2=abs(y[0])**2,abs(y[1])**2
    G={'pe':pre(mp,mpi)*W['pi']**2/2*S[0,0],'pm':pre(mp,mpi)*W['pi']**2/2*S[1,0],
       'ke':pre(mp,mK0)*W['K0']**2*S[0,1],'km':pre(mp,mK0)*W['K0']**2*S[1,1],
       'pinu':pre(mp,mpi)*W['pi']**2*y1,'npi':pre(mn,mpi)*W['pi']**2/2*y1,
       'kpnu':pre(mp,mKp)*(W['Kus']**2*y1+W['Kud']**2*y2),'nk':pre(mn,mK0)*(W['Kds']**2*y1+W['Kud']**2*y2)}
    G['npe']=2*G['pe'];G['npm']=2*G['pm']
    return {k:G[k]/HB*YR*L[k] for k in L}
def U(p):
    Z=(p[:9]+1j*p[9:18]).reshape(3,3); Q,R=np.linalg.qr(Z); return Q*(np.diag(R)/abs(np.diag(R)))
def solve(L,n=12,seed=0):
    rng=np.random.default_rng(seed); best=(1e99,)
    for t in range(n):
        p=rng.normal(size=42)
        if t%2: # start near x ~ CKM third-column direction
            x0=V[:,2].conj()+.01*(rng.normal(size=3)+1j*rng.normal(size=3)); p[:3],p[3:6]=x0.real,x0.imag
        def f(p,b):
            x=p[:3]+1j*p[3:6]; x=x/np.linalg.norm(x)
            l=np.log(np.array(list(ratios(x,U(p[6:24]),U(p[24:42]),L).values()))+1e-30); M=l.max(); return M+np.log(np.sum(np.exp(b*(l-M))))/b
        for b in(1,5,30): p=minimize(f,p,args=(b,),method='L-BFGS-B',options=dict(maxiter=400,maxfun=40000)).x
        x=p[:3]+1j*p[3:6];x/=np.linalg.norm(x); r=ratios(x,U(p[6:24]),U(p[24:42]),L); m=max(r.values())
        if m<best[0]: best=(m,r,x)
    return best
if __name__=='__main__':
    m,r,x=solve(LIM['now'],n=int(sys.argv[1]) if len(sys.argv)>1 else 12); print('floor MX=%.3g GeV x sqrt(aG*40)'%(1e14*m**.25)); print({k:round(v/m,3) for k,v in r.items()}); print(abs(x),abs(x@V))
