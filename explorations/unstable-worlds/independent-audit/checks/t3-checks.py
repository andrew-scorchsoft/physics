"""Independent checks: (1) B1's field-equation code as second eigenvector/gauge; (2) jump of c from the Poincare dual of S_1;
(3) triplet 3_0 averaging over S_1; (4) sign test."""
import numpy as np, itertools, scipy.linalg as sl
from math import sqrt
from source import *
import kk
def b1src(a2,sg=1):
    a=np.array(a2); b=kk.fluxes(a); g,Gam=kk.geom(a); F=kk.background(a,b)
    M,C,K=kk.build(a,b); L2=24/((b/a)**2).sum()
    N=sl.null_space(C,rcond=1e-9); Kr=N.T@K@N; Vr=N.T@K@M@N; w,v=sl.eigh((Vr+Vr.T)/2,2*Kr); w=2*w   # 2K = A2 normalisation
    x=N@v[:,0]; nb=len(kk.SH)
    H=sum(c*q for c,q in zip(x[:nb],kk.SH)); A=sum(c*q for c,q in zip(x[nb:],kk.S3))
    q=np.zeros(8); q[6],q[7]=1,2; q=kk.eta@q; q/=sqrt(np.array([0]*6+[1,2])@kk.eta@np.array([0]*6+[1,2]))
    al=np.sqrt(g); on=lambda T,r: T/np.einsum(','.join('abcdef'[:r])+'->'+'abcdef'[:r],*[al]*r)[...,None] if r>1 else T
    h=on(H,2); f4=on(kk.alt4(kk.cov(A,Gam)),4); G=on(F[...,None],4)[...,0]
    t=np.einsum('iiv->v',h); p=-t/6
    DG=sum(np.moveaxis(np.einsum('mlv,l...->m...v',h,np.moveaxis(G,ax,0)),0,ax) for ax in range(4))
    sG=star4(G); om=np.einsum('ab,v->abv',sG,5*p+t/2)-star4(DG)+star4(f4)
    d=(4*p+.5*(h[0,0]+h[1,1]))@q; W0=sG[0,1]; o=np.sign(W0)
    return w[0]*L2, d*4, om[0,1]@q*o*4*sqrt(L2)/4, b, W0*sqrt(L2)/4
for nm,pt in PTS.items():
    S=Src(pt,'adj'); F=S.F; W0=star4(F.G)[0,1]
    t,w=S.tw(S.X[:,0]); sg=np.sign(t)
    print(nm,'A2: m2L2,s/sig,w/4k',S.m2[0],sg*t*4,sg*w*S.L)
    r=b1src(F.a2); sg=np.sign(r[1]); print(nm,'B1:              ',r[0],sg*r[1],sg*r[2],'rho',r[4],'beta',r[3])
    # Poincare dual: PD^(8) = e3456 (x) Q-hat (unit coefficient); needs closed, exact
    PD=np.zeros((6,)*4+(8,)); T4=form_tensors(4); B4=antisym_basis(4); PD[...,7]=T4[B4.index((2,3,4,5))]
    print('  dPD=',np.abs(F.d(PD)).max(),end=' ')
    dc=[F.d(c) for c in S.Q.C3]; A=np.array([x.ravel() for x in dc]).T; sol=np.linalg.lstsq(A,PD.ravel(),rcond=1e-10)[0]
    print('exactness residual',np.abs(A@sol-PD.ravel()).max())
    J=np.concatenate([np.zeros(sum(S.Q.n[:2])),sol]); 
    rows=[]
    tot=0
    for i in range(15):
        jump=-(S.X[:,i]@S.Q.Kin@J); wi=S.tw(S.X[:,i])[1]; pred=wi/(S.m2[i]/F.L2); rows.append((jump,pred)); tot+=wi**2/(S.m2[i]/F.L2)
    rows=np.array(rows); print('  jump from PD vs w/m^2: max |difference|',np.abs(rows[:,0]-rows[:,1]).max(),' lowest:',rows[0], ' sum w^2/m^2 =',tot,' -W(J,J) =',-(J@S.Q.W@J),'(must be |PD|^2=1; the sum differs because the phi=-t/6 representative adds a 5D-diffeo jump in phi)')
    J2=sum(rows[i,0]*S.X[:,i] for i in range(15)); 
    # reconstructed jump is pure gauge + (0,c_PD)
    dif=(J2-J); dif=dif[S.Q.n[0]:]; Gg=S.Q.Gauge[S.Q.n[0]:]; r=dif-Gg@np.linalg.lstsq(Gg,dif,rcond=1e-10)[0]; print('  sum rule: metric part of total jump is pure gauge, residual',np.abs(r).max())
    # triplet: average densities over SU(2)_1
    from scipy.linalg import expm
    rng=np.random.default_rng(0); 
    x=S.X[:,0]; p,h,c=S.fields(x); dens=4*p+.5*(h[0,0]+h[1,1]); od=S.om2(x)[0,1]
    print('  densities at base point along T1..T8: t',np.round(dens,10),'w',np.round(od,10))
    T=adj; acc={k:np.zeros(2) for k in (0,1,6,7)}; 
    xs,ws=np.polynomial.legendre.leggauss(12); n=0
    # points of S_1: exp(phi T7) exp(theta T1), T7-rotation angle phi in [0,pi), theta in [0,pi/2] (roots +-2i)
    for u,wu in zip(xs,ws):
        th=np.arccos(u)/2
        for k in range(12):
            g=expm(np.pi*k/12*T[6])@expm(th*T[0])     # rho(g)
            for L in acc:
                v=g.T[:,L]                            # rho(g^-1) Lambda
                acc[L]+=wu/2/12*np.array([dens@v,od@v])
    print('  S_1 averages (t,w)/Vol: triplet T1,T2,T7 and Q=T8:',{f'T{k+1}':np.round(v,12) for k,v in acc.items()})
    print('  field content at base point along Q: phi_warp(2phi=dln g_AdS)=',p[7],' h blocks',np.round([h[0,0,7],h[2,2,7],h[4,4,7]],8),' offblock',np.abs(h[...,7]-np.diag(np.diag(h[...,7]))).max(),' c_Q nonzero:',{b:round(c[b+(7,)],6) for b in antisym_basis(3) if abs(c[b+(7,)])>1e-9})
