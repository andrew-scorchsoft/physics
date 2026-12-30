"""Full analysis of one background point: spectrum, count, residuals, invariants, kinetic sign, sign flips."""
import sys
from modes import *
def Qmat(m,x):
    """symmetric quadratic-action matrix: S2=(1/2)u^T Q u int phi^2 (action int sqrt g (R-|G|^2/2)), x=m^2L^2"""
    E=sum(m.coE[k]*x**k for k in range(3)); L2=m.b.L2; mu=x/L2; o=m.off; n0,n1=len(m.T0),len(m.T1); Q=np.zeros((m.N,m.N))
    A=E[o['a']:o['a']+n0]; B=E[o['b']:o['b']+n0]
    Q[o['a']:o['a']+n0]=-(5*A+mu*B); Q[o['b']:o['b']+n0]=-(mu*A+(mu*mu-4*mu/L2)*B)
    s=slice(o['B'],o['B']+n1); Q[s]=2*mu*E[s]
    s=slice(o['h'],o['h']+len(m.TS)); Q[s]=-E[s]
    s=slice(o['c3'],o['c3']+len(m.T3)); Q[s]=E[s]/6
    s=slice(o['c12'],o['c12']+len(m.T2)); Q[s]=-mu*E[s]/2
    return Q
def refine(m,x):
    """polish eigenvalue by Rayleigh on symmetric reduced Q (cubic convergence)"""
    V=m.Comp
    for _ in range(3):
        u=np.linalg.svd(m.pencil_x(x)@V)[2][-1]; u=V@u
        q=u@Qmat(m,x)@u; dq=u@(Qmat(m,x+1e-3)-Qmat(m,x-1e-3))@u/2e-3; x=x-q/dq
    return x
def analyse(a,flux=1,verbose=True,rho=RHO8):
    b=BG(*a,fluxsign=flux,rho=rho); m=Modes(b); sp=m.spectrum(); m.coE=m.fit(trrev=False)
    asym=max(abs(Qmat(m,x)-Qmat(m,x).T).max() for x in(1.3,-7.7)); 
    vals=[]; 
    for z,sv,k in sp:
        if not any(abs(z-v)<1e-5*max(1,abs(z)) for v,_ in vals): vals.append((z,k))
    out=[]
    for z,k in vals:
        x=z.real; U=m.Comp@np.linalg.svd(m.pencil_x(x)@m.Comp)[2][-k:].T
        if k==1 and abs(x)>1e-6: x=refine(m,x)
        dQ=(Qmat(m,x+1e-3)-Qmat(m,x-1e-3))/2e-3/b.L2**-1   # d/d(m^2)
        kin=np.linalg.eigvalsh(U.T@dQ@U) if abs(x)>1e-6 else [np.nan]*k
        out.append((x,z.imag,k,kin,U))
    info=dict(N=m.N,gauge=m.Gau.shape[1],gres=m.gres,leak=m.leak,cs=m.cs,fit=m.fiterr,asym=asym,count=sum(o[2] for o in out),
      imag=max(abs(o[1]) for o in out))
    if verbose:
        print('point',[mp.nstr(mp.mpf(t),14) for t in a],'flux sign',flux,'| Sigma',mp.nstr(S(*a),3),'fluxsum',b.fluxres,'bg residual',b.bgres,'L^2/R^2 %.10f'%b.L2)
        print('  f1,f2,f3 =',np.round(b.fl,8),' params',m.N,'gauge',info['gauge'],'phys modes',info['count'])
        print('  gauge residual %.1e, off-ansatz leak %.1e, CS term %.1e, m^2-poly fit %.1e, Q asymmetry %.1e, max|Im m^2L^2| %.1e'%tuple(info[k] for k in('gres','leak','cs','fit','asym','imag')))
        for x,_,k,kin,U in out: print('  m2L2=%.10f x%d  kinetic %s %s'%(x,k,np.array2string(np.array(kin),precision=4),'<-- BELOW BF' if x<-4-1e-9 else ''))
    return b,m,out,info
def inspect(b,m,x,u):
    """residual of every component of the 11D equations at complex Delta, and gauge invariants"""
    Del=2+np.sqrt(complex(4+x)); u=u/np.linalg.norm(u)
    h,c=m.expand(u,Del); dX,dE,dM,dG=b.lin(h,c,Del)
    print('  mode m2L2=%.10f Delta=%s'%(x,np.round(Del,8)))
    print('   11D residuals: Einstein %.1e, 3-form %.1e, dG closure %.1e (field size h %.2f c %.2f dG %.2f, dRic %.1f)'%(abs(dX).max(),abs(dM).max(),abs(antisym(b.D(dG,4,Del)[4:,4:,4:,4:,4:] if False else dG,4)-dG).max(),abs(h).max(),abs(c).max(),abs(dG).max(),abs(b.dR).max()))
    print('   distance of unit mode from the pure-gauge subspace %.4f'%np.linalg.norm(u-m.Gau@(m.Gau.T@u)))
    nz=np.linalg.norm
    print('   invariant d|G|^2 (=d(G_MNPQ G^MNPQ)/24, scalar in 8): norm %.6f'%(nz(b.dG2)/24))
    R=b.dR-np.einsum('mpa,pn->mna',h,b.Ric)     # d(Ric^M_N) mixed
    rr=np.diag(b.Ric)[5:]; blk=0; tr=[]
    for i in range(6):
        for j in range(6):
            if abs(rr[i]-rr[j])<1e-8: blk+=nz(R[5+i,5+j])**2
    for p in range(3): tr.append(nz(R[5+2*p,5+2*p]+R[6+2*p,6+2*p])/2)
    print('   invariant: eigenblock part of d(Ric^m_n), norm %.6f ; shifts of the Ricci eigenvalue on root planes 1,2,3: %s'%(blk**.5,np.round(tr,6)))
    print('   coefficient content |h_mn|=%.4f |c_mnp|=%.4f'%(nz(u[m.off['h']:m.off['c3']]),nz(u[m.off['c3']:m.off['c12']])))
if __name__=="__main__":
    np.set_printoptions(linewidth=170,precision=8,suppress=True)
    p1=(mp.mpf('2.87736'),mp.findroot(lambda y:S(mp.mpf('2.87736'),y),6.65334)); p2=(mp.mpf('3.55091'),mp.findroot(lambda y:S(mp.mpf('3.55091'),y),6.345682))
    tri=(mp.findroot(lambda x:S(x,mp.mpf('1.5')),2.848),mp.mpf('1.5')); boo=(mp.findroot(lambda x:S(x,3),8.348),mp.mpf(3))
    P={'ke':(2,2),'im':(4,4),'p1':p1,'p2':p2,'tri':tri,'boo':boo}
    for nm in sys.argv[1:]:
        fl=-1 if nm.endswith('-') else 1; nm=nm.rstrip('-'); print('=====',nm)
        b,m,out,info=analyse(P[nm],fl)
        x,_,k,kin,U=out[0]; inspect(b,m,x,U[:,0])
