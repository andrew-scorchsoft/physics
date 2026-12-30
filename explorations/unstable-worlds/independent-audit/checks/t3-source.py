"""Linear source of a probe M5 on S_1 for each mode; see RESULT.md."""
import numpy as np, sys, itertools
from math import sqrt,pi
from flag import *
PTS={'p1':(2.87736498483033,6.65331412229072),'p2':(3.55091105356851,6.34567957803825)}
KSL={'p1':None,'p2':None}
eps=np.zeros((6,)*6)
for p in itertools.permutations(range(6)): eps[p]=round(np.linalg.det(np.eye(6)[list(p)]))
def star4(F): return np.einsum('abcdef,cdef...->ab...',eps,F)/24     # (*F)_{ab}
def star3(F): return np.einsum('abcdef,def...->abc...',eps,F)/6
class Src:
    def __init__(s,pt,rep,verbose=False):
        F=Flag(*pt,rep=rep); Q=Quad(F); s.F,s.Q=F,Q
        ev=Q.physical(); s.m2=ev*F.L2; s.L=sqrt(F.L2); s.dim=F.V
        nP,nH,nC=Q.n; h=Q.vec                                     # (h,c) coords, K-orthonormal
        s.X=np.vstack([-Q.tr[:,nP:]@h/6,h])                       # with phi=-t/6
        s.q=np.zeros(F.V); s.q[7 if F.V==8 else 0]=1              # unit singlet direction
    def fields(s,x):
        p=sum(a*y[0] for a,y in zip(x,s.Q.X)); h=sum(a*y[1] for a,y in zip(x,s.Q.X)); c=sum(a*y[2] for a,y in zip(x,s.Q.X))
        return p,h,c
    def om2(s,x):
        p,h,c=s.fields(x); G=s.F.G; t=np.einsum('iiv->v',h)
        DG=sum(np.moveaxis(np.einsum('mlv,l...->m...v',h,np.moveaxis(G,ax,0)),0,ax) for ax in range(4))
        sG=star4(G)
        return np.einsum('ab,v->abv',sG,5*p+t/2)-star4(DG)+star4(s.F.d(c))
    def tw(s,x,vec=None):
        """t/Vol(S1), w/Vol(S1) for field value along `vec` (default singlet)"""
        q=s.q if vec is None else vec
        p,h,c=s.fields(x); d=4*p+0.5*(h[0,0]+h[1,1])
        return d@q, s.om2(x)[0,1]@q
# canonical normalisation: X=Phi*e ; S=(1/2k5^2)(1/dim)(-1/2)(dPhi)^2 = (1/k5^2)(-1/2)(dchi)^2, chi=Phi/sqrt(2 dim)
if __name__=='__main__':
    for nm,pt in PTS.items():
        for rep in ('triv','adj'):
            S=Src(pt,rep); F=S.F; W0=star4(F.G)[0,1]; norm=sqrt(2*S.dim)
            print('\n==',nm,rep,'L2/R2=',F.L2,'a2/R2=',F.a2,' rho_S1 = L*(*G)_12/4 =',S.L*W0/4,' paper L R^2 f1/(4 a1^2)=',S.L*F.f1/(4*F.a2[0]))
            print(' star G closed:',np.abs(np.einsum('ab,v->abv',star4(F.G),np.ones(F.V))[0,1]).max(), 'einst res',F.einst)
            rng=np.random.default_rng(1)
            for i,m in enumerate(S.m2):
                x=S.X[:,i]; t,w=S.tw(x); tc,wc=t*norm,w*norm      # d sigma/dchi /sigma  ,  w/Vol
                if tc<0 or (abs(tc)<1e-12 and wc<0): x=-x; S.X[:,i]*=-1; t,w,tc,wc=-t,-w,-tc,-wc
                # gauge change
                g=S.Q.Gauge@rng.normal(size=S.Q.Gauge.shape[1]) if S.Q.Gauge.shape[1] else 0*x
                t2,w2=S.tw(x+g); dg=max(abs(t2-t),abs(w2-w))
                # Bianchi d F7=0 : d om2 = sgn m2 * c
                p,h,c=S.fields(x); dom=F.d(S.om2(x)); sc=star3(c); a=np.vdot(sc,dom)/np.vdot(sc,sc) if np.vdot(sc,sc)>1e-20 else np.nan
                r=np.abs(dom-a*sc).max()
                nu2=4+m
                D=2+np.sqrt(nu2+0j)
                print(f' {i:2d} m2L2={m:14.9f} s/sig={tc: .8f} w/(4k)={wc*S.L/4: .8f} t_D5=w/(Dk)={(wc*S.L/D).real: .8f}  |gauge|={np.abs(g).max():.1f} change={dg:.1e}  dOm/(*c m2)={a*F.L2/m: .8f} res={r:.1e}')
