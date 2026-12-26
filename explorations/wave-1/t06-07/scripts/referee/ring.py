"""Independent engine for the referee's check of T06-07 (written before reading the author's proof).

Weak form of the static axisymmetric perturbation equations about extremal Reissner-Nordstrom,
in a near-horizon expansion.  Background, scaled by rho -> lam rho, t -> t/lam:
   ds2 = -(rho/(1+lam rho))^2 dt2 + (1+lam rho)^2 (drho2/rho2 + dOmega2),  L0 = sqrt(-g)(R - F^2).
A "number" is a truncated polynomial in nilpotent bookkeeping letters
   a, b (mode and test function, squares vanish), eps (first order only), lam (up to lam^2).
If the mode is rho^g and the test function rho^(-1-g-n), the a b lam^n part of the Lagrangian is
C/rho, no total derivative can contribute, so C (integrated over the sphere) IS the matrix element
of the linearised equations.  No integration by parts and no symbolic algebra are needed.
"""
import numpy as np
from numpy.polynomial import legendre as Lg
# coordinates: 0=t 1=phi 2=rho 3=theta
PAIRS=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
def _table():
    el=[(a,b,e,n) for e in range(2) for n in range(3) for a in range(2) for b in range(2)]
    ix={k:i for i,k in enumerate(el)}; T=[]
    for i,x in enumerate(el):
        for j,y in enumerate(el):
            z=tuple(p+q for p,q in zip(x,y))
            if z in ix: T.append((i,j,ix[z]))
    return el,ix,T
EL,IX,T=_table(); D=len(EL)
T0=[t for t in T if t[2]<12]            # no eps
class Ring:
    def __init__(s,eps): s.D=24 if eps else 12; s.T=T if eps else T0
    def z(s,shape,B,c=False): return np.zeros((s.D,)+shape+(B,),dtype=complex if c else float)
    def mul(s,sub,A,B):
        """einsum with ring multiplication; sub like 'ab,bc->ac' (batch index Z implied)"""
        l,r=sub.split('->'); l1,l2=l.split(','); e=f'{l1}Z,{l2}Z->{r}Z'
        out=None
        nzA=[bool(np.any(A[i])) for i in range(s.D)]; nzB=[bool(np.any(B[i])) for i in range(s.D)]
        for i,j,k in s.T:
            if nzA[i] and nzB[j]:
                x=np.einsum(e,A[i],B[j])
                if out is None: out=np.zeros((s.D,)+x.shape,dtype=np.result_type(A,B))
                out[k]+=x
        if out is None:
            x=np.einsum(e,A[0],B[0]); out=np.zeros((s.D,)+x.shape,dtype=np.result_type(A,B))
        return out
    def inv(s,g):
        n=g.shape[1]; B=g.shape[-1]; x=np.zeros_like(g)
        x[0]=np.moveaxis(np.linalg.inv(np.moveaxis(g[0],-1,0)),0,-1)
        for _ in range(3): x=2*x-s.mul('ab,bc->ac',s.mul('ab,bc->ac',x,g),x)
        return x
    def sqrt(s,d):
        y=np.zeros_like(d); y[0]=1/np.sqrt(d[0]); one=np.zeros_like(d); one[0]=1
        for _ in range(3): y=0.5*s.mul(',->',y,3*one-s.mul(',->',d,s.mul(',->',y,y)))
        return s.mul(',->',d,y)
def leg(l,x):
    """P_l(cos th) and th-derivatives 0..4"""
    c=np.zeros(l+1); c[l]=1; p=[Lg.legval(x,Lg.legder(c,k)) if k else Lg.legval(x,c) for k in range(5)]
    s=np.sqrt(1-x*x)
    d1=-s*p[1]; d2=s**2*p[2]-x*p[1]; d3=-s**3*p[3]+3*s*x*p[2]+s*p[1]
    d4=s**4*p[4]-6*s*s*x*p[3]+(3*x*x-4*s*s)*p[2]+x*p[1]
    return p[0],d1,d2,d3,d4
def basis(l,x):
    """8 static axisymmetric perturbations: list of (kind,a,b,rho power,[Theta,Theta',Theta''])"""
    P=leg(l,x); s=np.sqrt(1-x*x); c=x; L=l*(l+1)
    f=[P[0],P[1],P[2]]; g=[P[1],P[2],P[3]]
    s2=[s*s,2*s*c,2*(c*c-s*s)]
    def pr(u,v): return [u[0]*v[0],u[1]*v[0]+u[0]*v[1],u[2]*v[0]+2*u[1]*v[1]+u[0]*v[2]]
    st=[s,c,-s]
    w=[P[2]+L/2*P[0],P[3]+L/2*P[1],P[4]+L/2*P[2]]         # traceless part of D D P_l, theta theta
    return [[('g',0,0,2,f)],[('g',2,2,-2,f)],[('g',2,3,-1,g)],
            [('g',3,3,0,f),('g',1,1,0,pr(s2,f))],[('g',3,3,0,w),('g',1,1,0,[-q for q in pr(s2,w)])],
            [('g',0,1,1,pr(st,g))],[('A',0,None,1,f)],[('A',1,None,0,pr(st,g))]]
def fall(p,k):
    r=1.
    for i in range(k): r*=p-i
    return r
class Fields:
    """metric and potential with first and second derivatives, at rho=1 and theta nodes"""
    def __init__(s,R,x,B): 
        s.R=R; s.x=x; s.g=R.z((4,4),B); s.dg=R.z((4,4,4),B); s.ddg=R.z((4,4,4,4),B); s.dA=R.z((4,4),B); s.ddA=R.z((4,4,4),B)
    def add(s,kind,a,b,p,Th,amp,key):
        """amp * rho^p Theta * letter[key]; amp broadcast over batch"""
        i=IX[key]
        r=[1.,p,p*(p-1)]
        d1={2:r[1]*Th[0],3:r[0]*Th[1]}
        d2={(2,2):r[2]*Th[0],(2,3):r[1]*Th[1],(3,2):r[1]*Th[1],(3,3):r[0]*Th[2]}
        if kind=='g':
            for (m,n) in {(a,b),(b,a)}:
                s.g[i,m,n]+=amp*Th[0]
                for c in d1: s.dg[i,c,m,n]+=amp*d1[c]
                for c in d2: s.ddg[i,c[0],c[1],m,n]+=amp*d2[c]
        else:
            for c in d1: s.dA[i,c,a]+=amp*d1[c]
            for c in d2: s.ddA[i,c[0],c[1],a]+=amp*d2[c]
def background(F,al):
    x=F.x; s=np.sqrt(1-x*x); o=np.ones_like(x); z=0*x
    one=[o,z,z]; s2=[s*s,2*s*x,2*(x*x-s*s)]; cs=[x,-s,-x]
    for n,c in enumerate([-1.,2.,-3.]): F.add('g',0,0,2+n,one,c,(0,0,0,n))      # -(1+x)^-2
    for n,c in enumerate([1.,2.,1.]):
        F.add('g',2,2,-2+n,one,c,(0,0,0,n)); F.add('g',3,3,n,one,c,(0,0,0,n)); F.add('g',1,1,n,s2,c,(0,0,0,n))
    for n,c in enumerate([1.,-1.,1.]): F.add('A',0,None,1+n,one,c*np.cos(al),(0,0,0,n))
    F.add('A',1,None,0,cs,np.sin(al),(0,0,0,0))
def geometry(F):
    R=F.R; m=R.mul; gi=R.inv(F.g); dg=F.dg
    G=0.5*(np.einsum('zbacZ->zabcZ',dg)+np.einsum('zcabZ->zabcZ',dg)-dg)               # Gamma_{a,bc}
    Gu=m('ea,abc->ebc',gi,G)
    dd=F.ddg
    Rm=0.5*(np.einsum('zbcadZ->zabcdZ',dd)+np.einsum('zadbcZ->zabcdZ',dd)-np.einsum('zacbdZ->zabcdZ',dd)-np.einsum('zbdacZ->zabcdZ',dd))
    q=m('ebc,ead->abcd',Gu,G); Rm=Rm+q-np.einsum('zabdcZ->zabcdZ',q)
    g=F.g; det=(m(',->',g[:,0,0],g[:,1,1])-m(',->',g[:,0,1],g[:,0,1])); d2=(m(',->',g[:,2,2],g[:,3,3])-m(',->',g[:,2,3],g[:,2,3]))
    vol=R.sqrt(-m(',->',det,d2))
    Fl=F.dA-np.swapaxes(F.dA,1,2)
    return gi,Gu,Rm,vol,Fl
def L0(F):
    R=F.R; m=R.mul; gi,Gu,Rm,vol,Fl=geometry(F)
    Ric=m('ac,abcd->bd',gi,Rm); Rs=m('bd,bd->',gi,Ric)
    Fu=m('ac,cb->ab',gi,Fl); F2=-m('ab,ba->',Fu,Fu)          # F_ab F^ab
    return m(',->',vol,Rs-F2)
def weyl(R,g,gi,Rm):
    m=R.mul; Ric=m('ac,abcd->bd',gi,Rm); Rs=m('bd,bd->',gi,Ric)
    P=0.5*(Ric-m(',ab->ab',Rs,g)/6)
    q=m('ac,bd->abcd',g,P)+m('ac,bd->abcd',P,g)
    return Rm-(q-np.einsum('zabdcZ->zabcdZ',q))
def biv(R,F,gi):
    q=R.mul('ac,bd->abcd',gi,gi); q=q-np.einsum('zabdcZ->zabcdZ',q)
    return np.array([[q[:,p[0],p[1],r[0],r[1]] for r in PAIRS] for p in PAIRS]).transpose(2,0,1,3)
EPS=np.zeros((6,6))
for i,p in enumerate(PAIRS):
    for j,q in enumerate(PAIRS):
        if len(set(p+q))==4:
            perm=list(p+q); sg=1
            for a in range(4):
                for b in range(a): sg*=1 if perm[b]<perm[a] else -1
            EPS[i,j]=sg
def ops(F,want):
    """six- and four-derivative scalars built from F+ = (F - i*F)/2 and W+; every contraction is over
    all index values, e.g. S = F+_ab F+^ab, WW = W+_abcd W+^abcd, FWF = F+^ab W+_abcd F+^cd."""
    R=F.R; m=R.mul; gi,Gu,Rm,vol,Fl=geometry(F)
    W=weyl(R,F.g,gi,Rm); G=biv(R,F,gi)
    Wp=np.array([[W[:,p[0],p[1],r[0],r[1]] for r in PAIRS] for p in PAIRS]).transpose(2,0,1,3)
    f=np.array([Fl[:,p[0],p[1]] for p in PAIRS]).transpose(1,0,2)
    E=np.einsum('ij,zZ->zijZ',EPS,vol)
    st=m('ij,jk->ik',E,G)                                       # (*X)_i = st_ij X_j
    fp=0.5*(f-1j*m('ij,j->i',st,f)); wp=0.5*(Wp-1j*m('ij,jk->ik',st,Wp)); wm=np.conj(wp); fm=np.conj(fp)
    U=m('ij,jk->ik',G,wp); Um=np.conj(U); fu=m('ij,j->i',G,fp)
    S=2*m('i,i->',fu,fp); Sb=np.conj(S)
    out={}
    WW=4*m('ij,ji->',U,U); X=2*m('ij,j->i',wp,fu)                # X_ab = W+_abcd F+^cd
    Xu=m('ij,j->i',G,X); Y=2*m('i,i->',fu,X)
    lib={'S2':lambda:m(',->',S,S),'SSb':lambda:m(',->',S,Sb),'FWF':lambda:Y,
     'S3':lambda:m(',->',S,m(',->',S,S)),'S2Sb':lambda:m(',->',m(',->',S,S),Sb),'SWW':lambda:m(',->',S,WW),
     'FWWF':lambda:2*m('i,i->',X,Xu),'SWbWb':lambda:m(',->',S,np.conj(WW)),
     'WW':lambda:WW,'S2WW':lambda:m(',->',m(',->',S,S),WW),'SFWWF':lambda:m(',->',S,2*m('i,i->',X,Xu)),'S3Sb':lambda:m(',->',m(',->',S,S),m(',->',S,Sb)),'RF4':lambda:m(',->',m('bd,bd->',gi,m('ac,abcd->bd',gi,Rm)),m(',->',S+Sb,S+Sb)),
     'ExF':lambda:RicFF(),
     'W3':lambda:8*m('ij,ji->',m('ij,jk->ik',U,U),U),'SbFWF':lambda:m(',->',Sb,Y),'SFWF':lambda:m(',->',S,Y)}
    def RicFF():     # (field equation)^ab F_ac F_b^c * F^2 : a field redefinition, so it must be invisible to everything
        Ric=m('ac,abcd->bd',gi,Rm); Fu=m('ac,cb->ab',gi,Fl); FF=-m('ac,cb->ab',Fl,Fu); F2=S+Sb   # F_ac F_b^c
        E=Ric-2*FF+0.5*m('ab,->ab',F.g,F2); up=m('ab,bc->ac',m('ab,bc->ac',gi,FF),gi)
        return m(',->',m('ab,ab->',E,up),F2)
    der={'dS2F4','dSdSb','N'}
    if der&set(want):
        dF=np.einsum('zcabZ->zcabZ',F.ddA)-np.einsum('zcbaZ->zcabZ',F.ddA)
        q=m('eca,eb->cab',Gu,Fl); dF=dF-q+np.einsum('zcbaZ->zcabZ',q)     # nabla_c F_ab  (Gamma^e_ca F_eb + Gamma^e_cb F_ae)
        df=np.array([dF[:,:,p[0],p[1]] for p in PAIRS]).transpose(1,2,0,3)
        dfp=0.5*(df-1j*m('ij,cj->ci',st,df)); dfu=m('ij,cj->ci',G,dfp)
        M=2*m('ci,di->cd',dfu,dfp)                               # nabla_c F+_ab nabla_d F+^ab
        dS=2*2*m('i,ci->c',fu,dfp)
        def T():
            fpm=np.zeros((R.D,4,4,F.g.shape[-1]),dtype=complex)
            for i,p in enumerate(PAIRS): fpm[:,p[0],p[1]]=fp[:,i]; fpm[:,p[1],p[0]]=-fp[:,i]
            h=m('ac,cb->ab',gi,fpm); return m('ac,cb->ab',h,m('ac,bc->ab',np.conj(h),gi))   # F+^a_c F-^{cb}-type, symmetric traceless
        lib['dS2F4']=lambda:m(',->',S,m('ab,ab->',gi,M))
        lib['dSdSb']=lambda:m('a,a->',m('ab,b->a',gi,dS),np.conj(dS))
        lib['N']=lambda:m('ab,ab->',T(),M)
    return {k:m(',->',vol,lib[k]()) for k in want}
