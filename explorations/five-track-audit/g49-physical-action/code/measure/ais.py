"""Annealed importance sampling of the undeformed matrix integrals on the real cycle (C_{D^2}=1).
weight |Pf| exp(-S_B), sign(Pf) kept. usage: ais.py mode N T s seed"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,sys
from math import pi,log
from multiprocessing import Pool
from model import *
from scipy.special import gammaln
NU=5.
def build(mode):
    if mode=='k1': return Model(1)
    if mode=='ikkt': return Model(2,d3=False,suchi=True)
    if mode[:2]=='k2': return Model(2)
    if mode=='k2lit': return Model(2,y4=1)   # Yukawa phase exactly as printed in SWY
def logexpected(mode):   # in measure prod dRe dIm for w (SWY d^4w = 4 dRe dIm per instanton)
    if mode=='k1': return log(64*pi**5.5/4)
    if mode=='ikkt': return log(2**-6*(2*pi)**15*2**1.5*pi**.5*1.25)
    V=2**1.5*pi**2
    return log(2.**21*pi**21*2**.5*V/16)          # corresponds to z_2 = 1
def run(arg):
    mode,N,T,s,seed=arg
    m=build(mode);rng=np.random.default_rng(seed)
    n=m.nb;nf=m.nf
    D=np.ones(n)
    if mode[:2]=='k2': D[:12]=.66;D[12:36]=.40;D[36:]=.86
    m.M=m.M*D[:,None,None];m.Q=m.Q*D[None,:,None]*D[None,None,:]
    ii,pp,qq=np.nonzero(m.M);vv=m.M[ii,pp,qq]
    Mflat=np.zeros((n,nf*nf),complex);Mflat[ii,pp*nf+qq]=vv
    qi,qa,qb=np.nonzero(m.Q)
    Qf=m.Q.reshape(len(m.c)*n,n)
    import scipy.sparse as sp
    Ms=sp.csr_matrix(Mflat);MsT=sp.csr_matrix(Mflat.T); Qs=sp.csr_matrix(Qf)
    # transposed trace: d/dx_i 1/2 log|det| = 1/2 Re sum M^{-1}_{qp} (M_i)_{pq}
    def ev(x):
        A=(MsT@x.T).T.reshape(-1,nf,nf)
        inv=np.linalg.inv(A);ld=0.5*np.linalg.slogdet(A)[1]
        gp=0.5*(Ms@inv.transpose(0,2,1).reshape(len(x),-1).T).T.real
        Qx=(Qs@x.T).T.reshape(len(x),len(m.c),n)
        q=np.einsum('bqi,bi->bq',Qx,x)
        return ld,gp,(q*q)@m.c,4*np.einsum('bq,bqi->bi',q*m.c,Qx)
    x=rng.normal(size=(N,n))*s/np.sqrt(rng.chisquare(NU,size=N)/NU)[:,None];ld,gp,SB,gS=ev(x)
    U0=lambda x:0.5*(NU+n)*np.log1p((x*x).sum(1)/(NU*s*s))
    G0=lambda x:(NU+n)*x/(NU*s*s+(x*x).sum(1)[:,None])
    # schedule denser near 0
    ts=np.linspace(0,1,T+1)**2.5
    lw=np.zeros(N);eps=0.3*s
    for a,b in zip(ts[:-1],ts[1:]):
        x2=U0(x)
        lw+=(b-a)*(ld-SB+x2)
        U=lambda ld,SB,x:-b*(ld-SB)+(1-b)*U0(x)
        G=lambda gp,gS,x:-b*(gp-gS)+(1-b)*G0(x)
        p=rng.normal(size=x.shape);g=G(gp,gS,x)
        ph=p-0.5*eps*g;y=x+eps*ph
        r=ev(y);p2=ph-0.5*eps*G(r[1],r[3],y)
        dH=U(r[0],r[2],y)-U(ld,SB,x)+0.5*(p2**2-p**2).sum(1)
        acc=np.log(rng.random(N))<-np.nan_to_num(dH,nan=1e9)
        x[acc]=y[acc];ld[acc]=r[0][acc];gp[acc]=r[1][acc];SB[acc]=r[2][acc];gS[acc]=r[3][acc]
        eps*=np.exp(0.15*(acc.mean()-0.6))
    lw+=np.log(D).sum()+gammaln(NU/2)-gammaln((NU+n)/2)+0.5*n*log(NU*pi*s*s)
    A=(MsT@x.T).T.reshape(-1,nf,nf)
    ph=np.array([pf(q) for q in A]);sg=ph/abs(ph)
    if mode!='k2lit': assert abs(sg.imag).max()<1e-6; sg=sg.real
    return lw,sg,x*D,SB
if __name__=='__main__':
    mode=sys.argv[1];N,T=int(sys.argv[2]),int(sys.argv[3]);s=float(sys.argv[4]);seed=int(sys.argv[5])
    with Pool(4) as P: R=P.map(run,[(mode,N,T,s,seed*100+i) for i in range(4)])
    lw=np.concatenate([r[0] for r in R]);sg=np.concatenate([r[1] for r in R]);x=np.concatenate([r[2] for r in R]);SB=np.concatenate([r[3] for r in R])
    L=logexpected(mode);z=np.exp(lw-L)
    sgc=sg;sg=sg.real;est=(z*sg).mean();err=(z*sg).std()/len(z)**.5;w=z/z.sum()
    print(f"{mode} N={len(z)} T={T} s={s}: Z/Z_ref={est:.4f} +- {err:.4f}; |Pf|-quenched {z.mean():.4f}; <sign>={(w*sgc).sum():.4f}; ESS={1/(w*w).sum():.0f}; <S_B>={(w*SB).sum():.2f}; <x^2>/n={(w*(x*x).sum(1)).sum()/x.shape[1]:.3f}; max w={w.max():.3g}")
    if mode[:2]=='k2':
        r2=lambda a,b:(w*(x[:,a:b]**2).mean(1)).sum()
        print('   <a^2>,<chi^2>,<w^2> per comp',r2(0,12),r2(12,36),r2(36,44))
    if mode[:2]=='k2':
        W=np.zeros((len(x),3));wr=x[:,36::2];wi=x[:,37::2];ww=(wr+1j*wi).reshape(-1,2,2)
        W=np.einsum('bui,cuv,bvi->bc',ww.conj(),pauli,ww).real
        ws=w*sg/(w*sg).sum();print('   <(TrW^c)^2>',ws@W**2,' <(TrW^c)^4>',ws@W**4,'  physical: z*<(TrW)^4>/768 =',est*(ws@W**4).mean()/768,' SWY claims 8k=16 and 192k^2=768')
    np.savez(f'ais_{mode}_{seed}.npz',lw=lw,sg=sg,x=x)
