"""Mass floor with both boson types: M1 = floor on the SU(5)-type mass, for t=(M1/M2)^2=k2^2/k1^2. Same inputs as su5_floor.py. Channels combined at amplitude level."""
import sys,numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize
from su5_floor import *
A_,B_,An,Bn=W['Kud'],W['Kus'],W['Kud'],-W['Kds']
def rat(p,t,L):
    x=p[:3]+1j*p[3:6]; x=x/np.linalg.norm(x); V2,V3,V4=U(p[6:24]),U(p[24:42]),U(p[42:60])
    y=x@V; z=y@V4.conj().T; q=(V4@V.conj().T)[:,0]; w=V2@V[0].conj(); zV3=z@V3
    cR=x[0]*V2[:2,:2]+np.outer(w[:2],y[:2]); cL=x[0]*V3[:2,:2].T+t*np.outer(zV3[:2],q[:2])
    S=abs(cR)**2+abs(cL)**2; N=lambda a,b:y[a]*V3[b]+t*V4[b,a]*zV3
    n2=lambda v:np.vdot(v,v).real
    pn=n2(N(0,0)); G={'pe':pre(mp,mpi)*W['pi']**2/2*S[0,0],'pm':pre(mp,mpi)*W['pi']**2/2*S[1,0],'ke':pre(mp,mK0)*W['K0']**2*S[0,1],'km':pre(mp,mK0)*W['K0']**2*S[1,1],
     'pinu':pre(mp,mpi)*W['pi']**2*pn,'npi':pre(mn,mpi)*W['pi']**2/2*pn,'kpnu':pre(mp,mKp)*n2(A_*N(1,0)+B_*N(0,1)),'nk':pre(mn,mK0)*n2(An*N(1,0)+Bn*N(0,1))}
    G['npe']=2*G['pe'];G['npm']=2*G['pm']
    return np.array([G[k]/HB*YR*L[k] for k in L]),list(L)
def one(a):
    t,seed=a; rng=np.random.default_rng(seed); p=rng.normal(size=60); L=LIM['now']
    if seed%2: x0=V[:,2].conj()+.02*rng.normal(size=3); p[:3],p[3:6]=x0.real,x0.imag
    if seed%3==2:   # near the analytic hiding point: V4 anti-diagonal, d^c_1 and u-type lepton with tau
        n=.03; pk=lambda M:np.r_[(M+n*rng.normal(size=(3,3))).ravel(),n*rng.normal(size=9)]
        x0=V[:,2].conj(); p[:3],p[3:6]=x0.real,x0.imag; P1=np.array([[0,0,1.],[1,0,0],[0,1,0]]); P2=P1[:,[1,0,2]]
        p[6:24]=pk([P1,P2][seed%2]); p[24:42]=pk([P1,P2][(seed//2)%2]); p[42:60]=pk(np.eye(3)[::-1])
    def f(p,b): l=np.log(rat(p,t,L)[0]+1e-30); M=l.max(); return M+np.log(np.exp(b*(l-M)).sum())/b
    for b in(1,5,30): p=minimize(f,p,args=(b,),method='L-BFGS-B',options=dict(maxiter=300,maxfun=30000)).x
    r,k=rat(p,t,L); return r.max(),dict(zip(k,(r/r.max()).round(2).tolist()))
if __name__=='__main__':
    with Pool(4) as P:
        for t in (0,1,.2,5):
            b=min(P.map(one,[(t,s) for s in range(24)]),key=lambda r:r[0]); print('k2^2/k1^2=%-4g floor M1=%.2e'%(t,1e14*b[0]**.25),b[1],flush=True)
