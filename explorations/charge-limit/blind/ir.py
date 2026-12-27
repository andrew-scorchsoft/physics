# horizon regularity of scale-invariant solutions, geometric side only (metric -> Ricci/Riemann), DeTurck 1D
from pde import *; from t3 import ax
def frame(s,U,a):
    _,d=s.FJ(U,a,False); G,dG,g,gi=d['G'],d['dG'],d['g'],d['gi']
    R=np.einsum('abdc...->abcd...',dG)-np.einsum('abcd...->abcd...',dG)+np.einsum('ace...,ebd...->abcd...',G,G)-np.einsum('ade...,ebc...->abcd...',G,G)
    Rl=np.einsum('ae...,ebcd...->abcd...',g,R); Ric=np.einsum('abad...->bd...',R)
    # local static null vector k=(e_t-e_s) at eta=1,E such that -k_t=E=1: k^t=1/|g_tt|, k^s=-1/sqrt(|gtt| gss)
    kt=1/np.sqrt(-g[0,0]); ks=-1/np.sqrt(g[1,1]); M=len(kt); k=np.zeros((4,M)); k[0]=kt; k[1]=ks
    # subtract trace part g_kk=0 so exact
    P=np.einsum('ab...,a...,b...->...',Ric,k,k)              # R_kk in the static frame (boost weight stripped)
    Tphi=np.einsum('abcd...,a...,c...->bd...',Rl,k,k)[3,3]*gi[3,3]
    return P,Tphi,d
def scale_sol(a,q,De,nz,hair=True,amp=None,a0=None):
    from cont import onset,aa
    s=S2(nz,1,De,q); U=s.dirvals(.1)
    if not hair:
        for b in (.1,.4,.6): U=s.solve(U,min(b,a))[0]
        U=s.solve(U,a)[0]; return s,U
    a0=aa(onset(q,De)); 
    for b in (.1,.4,.5,.6): U=s.solve(U,min(b,a0-1e-4))[0]
    ap=.16*(2/De)**.7; U[6]=ap*s.Z**2; r=None
    ii=6*s.M+nz-1; v=ap*.95; r=s.solve(U,a0,extra=(ii,v),itmax=40)
    if r is None or np.abs(r[0][6]).max()<ap/3: raise RuntimeError('start')
    U0,b0=r; dv=.05*(2/De)**.7; Up=None
    while (r[1]<a):   # march in axis-value of Q6 until a passed, then fix a
        g=r[0] if Up is None else 2*r[0]-Up
        rn=s.solve(g,r[1],extra=(ii,v+dv),itmax=15)
        if rn is None or rn[1]<.3: dv/=2; Up=None; assert dv>1e-5; continue
        Up=r[0]; al=r[1]; r=rn; v+=dv
    rr=s.solve(r[0],a); assert rr is not None and np.abs(rr[0][6]).max()>ap/4
    return s,rr[0]
if __name__=='__main__':
    for a,q in ((.6,None),(.75,2.),(1.,2.),(2.,2.),(1.,1.8)):
      for nz in (24,32):
        s,U=scale_sol(a,q or 2.,2,nz,hair=q is not None); P,T,d=frame(s,U,a)
        Q0,Q1,Q5,Q6=[ax(s,U[i])[0] for i in(0,1,5,6)]
        f=lambda v: np.polynomial.chebyshev.Chebyshev.fit(d and s.Z[s.it][-9:],v[-9:],7)(1.)
        c_geo=f(P)*Q1; c_field=4*(q or 0)**2*Q6**2*Q5**2/Q0*Q1
        print('a',a,'q',q,'nz',nz,'R_kk*lambda^2 on axis: geometry %.6f  field-eq formula %.6f ; transverse tidal*lambda^2 %.6f'%(c_geo,c_field,f(T)*Q1))
