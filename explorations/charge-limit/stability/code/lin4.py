# full linear operator about a static axisymmetric background: perturbations e^{Gt+i m phi}, de Donder gauge (background as reference) + Lorenz gauge.
import os; os.environ['OPENBLAS_NUM_THREADS']=os.environ.get('NTH','1'); os.environ['OMP_NUM_THREADS']=os.environ.get('NTH','1')
import numpy as np, scipy.linalg as sl
E_=lambda s,*a:np.einsum(s,*a,optimize='greedy' if len(a)>2 else False)
SY=[(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)]
def chris(g,dg,dd):
    M=g.shape[-1]; gi=np.moveaxis(np.linalg.inv(np.moveaxis(g,-1,0)),0,-1)
    L=.5*(dg+np.einsum('dcbm->dbcm',dg)-np.einsum('bcdm->dbcm',dg)); G=np.einsum('adm,dbcm->abcm',gi,L)
    dL=.5*(dd+np.einsum('dcbem->dbcem',dd)-np.einsum('bcdem->dbcem',dd)); dgi=-np.einsum('adem,dqm->aqem',np.einsum('apm,pqem->aqem',gi,dg),gi).transpose(0,1,2,3)
    dG=np.einsum('adem,dbcm->abcem',dgi,L)+np.einsum('adm,dbcem->abcem',gi,dL); return gi,G,dG,dgi
def E4(J,Gb,dGb,q,m2,gauge=1.):
    """J: dict of real or complex jets g,dg[a,b,c]=d_c g_ab,dd ; A,dA[b,c]=d_c A_b,ddA ; r,dr,ddr ; i,di,ddi. returns E_ab, mx_b, kgr, kgi, xi, chi"""
    g=J['g'];dg=J['dg'];dd=J['dd']; gi,G,dG,dgi=chris(g,dg,dd)
    Ric=np.einsum('abdam->bdm',dG)-np.einsum('abadm->bdm',dG)+np.einsum('em,ebdm->bdm',np.einsum('aaem->em',G),G)-np.einsum('adem,ebam->bdm',G,G)
    C=G-Gb; xi=np.einsum('cdm,acdm->am',gi,C); dxi=np.einsum('cdem,acdm->aem',dgi,C)+np.einsum('cdm,acdem->aem',gi,dG-dGb)
    t=np.einsum('cbm,cam->abm',g,dxi); Lie=.5*(np.einsum('cm,abcm->abm',xi,dg)+t+np.swapaxes(t,0,1))
    A,dA,ddA=J['A'],J['dA'],J['ddA']; r,dr,ddr,i,di,ddi=[J[k] for k in('r','dr','ddr','i','di','ddi')]
    F=np.swapaxes(dA,0,1)-dA   # F_ab=d_a A_b-d_b A_a, dA[b,a]=d_a A_b
    dF=np.einsum('bacm->abcm',ddA)-ddA   # d_c F_ab ; ddA[b,a,c]
    FF=np.einsum('acm,bcm->abm',F,np.einsum('bdm,cdm->bcm',F,gi)); F2=np.einsum('abm,abm->m',FF,gi)
    Dr=dr+q*A*i; Di=di-q*A*r
    S=2*(FF-g*F2/4)+4*(np.einsum('am,bm->abm',Dr,Dr)+np.einsum('am,bm->abm',Di,Di))+2*m2*g*(r*r+i*i)
    E=Ric+3*g-gauge*Lie-S
    Gc=np.einsum('cam,ecam->em',gi,G)
    mx=np.einsum('cam,abcm->bm',gi,dF)-np.einsum('em,ebm->bm',Gc,F)-np.einsum('aem,aebm->bm',np.einsum('cam,ecbm->aebm',gi,G)[:,:,0]*0,np.einsum('ecbm->ecbm',G)*0)
    H=np.einsum('cam,aem->cem',gi,F); mx=mx-np.einsum('ecbm,cem->bm',G,H)
    Jb=-2*q*(r*Di-i*Dr)
    chi=np.einsum('bcm,cbm->m',gi,dA)-np.einsum('bcm,dbcm,dm->m',gi,Gb,A)
    GA=np.einsum('dbcm,dm->bcm',Gb,A); dGA=np.einsum('dbcem,dm->bcem',dGb,A)+np.einsum('dbcm,dem->bcem',Gb,dA)
    dchi=np.einsum('bcem,cbm->em',dgi,dA)+np.einsum('bcm,cbem->em',gi,ddA)-np.einsum('bcem,bcm->em',dgi,GA)-np.einsum('bcm,bcem->em',gi,dGA)
    mx=mx-Jb+gauge*dchi
    divA=np.einsum('bcm,cbm->m',gi,dA)-np.einsum('em,em->m',Gc,A); Au=np.einsum('abm,bm->am',gi,A); A2=(Au*A).sum(0)
    bx=lambda dp,ddp:np.einsum('abm,abm->m',gi,ddp)-(Gc*dp).sum(0)
    # (D-iqA)^2 (r+ i im): real: box r +2q A.di + q divA i - q^2A^2 r ; imag: box i -2qA.dr - q divA r - q^2A^2 i
    kr=bx(dr,ddr)+2*q*(Au*di).sum(0)+q*divA*i-q*q*A2*r-m2*r; ki=bx(di,ddi)-2*q*(Au*dr).sum(0)-q*divA*r-q*q*A2*i-m2*i
    return E,mx,kr,ki,xi,chi
def bgjets(z,v,De):
    """v: (6,7,M) jets f,f_z,f_s,f_zz,f_zs,f_ss of the static solver, at R=1"""
    M=len(z); o=1-z*z
    def jet(p,dz,dzz,ks,f):
        F,Fz,Fs,Fzz,Fzs,Fss=v[:,f]; d1=np.zeros((4,M)); d2=np.zeros((4,4,M)); d1[1]=p*(Fs+ks*F); d1[2]=dz*F+p*Fz
        d2[1,1]=p*(Fss+2*ks*Fs+ks*ks*F); d2[2,2]=dzz*F+2*dz*Fz+p*Fzz; d2[1,2]=d2[2,1]=dz*(Fs+ks*F)+p*(Fzs+ks*Fz); return p*F,d1,d2
    iz=(z**-2,-2*z**-3,6*z**-4); p2=1/(z*z*o); d=2*z-4*z**3; p2z=-d*p2**2; p2zz=-(2-12*z*z)*p2**2+2*d*d*p2**3
    pr={(0,0):(-iz[0],-iz[1],-iz[2],2,0),(1,1):(*iz,0,1),(2,2):(p2,p2z,p2zz,0,2),(1,2):(*iz,0,3),(3,3):(iz[0]-1,iz[1],iz[2],0,4)}
    g=np.zeros((4,4,M));dg=np.zeros((4,4,4,M));dd=np.zeros((4,4,4,4,M))
    for (a,b),w in pr.items():
        V,D1,D2=jet(*w)
        for i,j in {(a,b),(b,a)}: g[i,j]=V;dg[i,j]=D1;dd[i,j]=D2
    A=np.zeros((4,M));dA=np.zeros((4,4,M));ddA=np.zeros((4,4,4,M)); A[0],dA[0],ddA[0]=jet(1+0*z,0*z,0*z,1,5)
    r,dr,ddr=jet(z**(De-1.),(De-1.)*z**(De-2.),(De-1.)*(De-2.)*z**(De-3.),0,6); Z=np.zeros(M)
    return dict(g=g,dg=dg,dd=dd,A=A,dA=dA,ddA=ddA,r=r,dr=dr,ddr=ddr,i=Z,di=0*dr,ddi=0*ddr)
def pack(e): return np.concatenate([np.array([e[0][a,b] for a,b in SY]),e[1],e[2][None],e[3][None]])
def coeffs(B,q,m2,gauge=1.,chunk=700):
    """C[e,f,k,M], k=0 value,1..4 first derivs, for coordinate components f (10 h_ab,4 A_a,phi_r,phi_i); second-derivative coefficients are -1/2 g^cd (metric) and g^cd"""
    M=B['g'].shape[-1]; out=np.zeros((16,16,5,M)); gi0,G0,dG0,_=chris(B['g'],B['dg'],B['dd']); e=1e-30
    for c in range(0,M,chunk):
        sl_=slice(c,c+chunk); b={k:v[...,sl_] for k,v in B.items()}; Gb,dGb=G0[...,sl_],dG0[...,sl_]
        for f in range(16):
            for k in range(5):
                J=dict(b)
                if f<10:
                    a1,b1=SY[f]; key='g' if k==0 else 'dg'; X=b[key].astype(complex)
                    for i,j in {(a1,b1),(b1,a1)}: X[(i,j) if k==0 else (i,j,k-1)]+=1j*e
                elif f<14: key='A' if k==0 else 'dA'; X=b[key].astype(complex); X[(f-10,) if k==0 else (f-10,k-1)]+=1j*e
                else:
                    nm='r' if f==14 else 'i'; key=nm if k==0 else 'd'+nm; X=b[key].astype(complex)
                    if k==0: X=X+1j*e
                    else: X[k-1]+=1j*e
                J[key]=X; out[:,f,k,sl_]=pack(E4(J,Gb,dGb,q,m2,gauge)).imag/e
    return out,gi0,G0
# ---- basis: list of fields, each a list of (coordinate component index, terms [(coef,za,rb)...], ks)
class T:  # function sum c z^a rho^b
    def __init__(s,t): s.t=t
    def d(s): return T([x for c,a,b in s.t for x in ((c*a,a-1,b),(-c*b,a+1,b-2)) if x[0]!=0])
    def __call__(s,z): r=np.sqrt(1-z*z); o=0*z+0j; 
    def ev(s,z): r=np.sqrt(1-z*z); return sum((c*z**float(a)*r**float(b) for c,a,b in s.t),0*z+0j)
def basis(m,De):
    # one-forms in (t,s,z,phi): e0=e^s dt, e1=ds, S+- = -dz/rho +- i rho dphi
    e0={0:(1.,0)};e1={1:(1.,0)}; Sp={2:(-1.,-1),3:(1j,1)};Sm={2:(-1.,-1),3:(-1j,1)}   # comp:(coef, rho power)
    def two(a,b,w):   # symmetric product a b z^-2 rho^w
        o={}
        for i,(c,p) in a.items():
            for j,(d,r) in b.items(): k=SY.index((min(i,j),max(i,j))); o.setdefault(k,[]).append((c*d*(1. if i==j else .5),-2,p+r+w))
        return o
    def add(x,y,s=1.):
        o={k:list(v) for k,v in x.items()}
        for k,v in y.items(): o.setdefault(k,[]).extend([(s*c,a,b) for c,a,b in v])
        return o
    one=lambda a,w:{10+i:[(c,0,p+w)] for i,(c,p) in a.items()}
    am=abs(m); F=[]   # (name, comps, ks, parity under t)
    if m==0:
        F=[('tt',two(e0,e0,0),2,0),('ss',two(e1,e1,0),0,0),('sq',add(two(e1,Sp,1),two(e1,Sm,1)),0,0),('D',add(two(Sp,Sp,2),two(Sm,Sm,2)),0,0),('T',two(Sp,Sm,0),0,0),('At',one(e0,0),1,0),('pr',{14:[(1.,De-1,0)]},0,0),
           ('ts',two(e0,e1,0),1,1),('tq',add(two(e0,Sp,1),two(e0,Sm,1)),1,1),('As',one(e1,0),0,1),('Aq',add(one(Sp,1),one(Sm,1)),0,1),('pi',{15:[(1.,De-1,0)]},0,1)]
    else:
        p1,p2,p3,p4=abs(m-1),abs(m+1),abs(m-2),abs(m+2)
        F=[('tt',two(e0,e0,am),2,0),('ss',two(e1,e1,am),0,0),('s+',two(e1,Sp,p1),0,0),('s-',two(e1,Sm,p2),0,0),('++',two(Sp,Sp,p3),0,0),('+-',two(Sp,Sm,am),0,0),('--',two(Sm,Sm,p4),0,0),('At',one(e0,am),1,0),('pr',{14:[(1.,De-1,am)]},0,0),
           ('ts',two(e0,e1,am),1,1),('t+',two(e0,Sp,p1),1,1),('t-',two(e0,Sm,p2),1,1),('As',one(e1,am),0,1),('A+',one(Sp,p1),0,1),('A-',one(Sm,p2),0,1),('pi',{15:[(1.,De-1,am)]},0,1)]
    return F
def duals(m,z):
    """rows: combinations of the 16 coordinate equations matching the fields"""
    r=np.sqrt(1-z*z); v0={0:1+0*z+0j};v1={1:1+0*z+0j}; Vp={2:-r/2+0j,3:-.5j/r};Vm={2:-r/2+0j,3:.5j/r}
    def two(a,b): return {(min(i,j),max(i,j),i,j):c*d for i,c in a.items() for j,d in b.items()}
    def row2(a,b):
        W=np.zeros((16,len(z)),complex)
        for i,c in a.items():
            for j,d in b.items(): W[SY.index((min(i,j),max(i,j)))]+=c*d*z*z
        return W
    def row1(a): 
        W=np.zeros((16,len(z)),complex)
        for i,c in a.items(): W[10+i]+=c
        return W
    def sc(k): W=np.zeros((16,len(z)),complex); W[k]=1; return W
    if m==0: return [row2(v0,v0),row2(v1,v1),row2(v1,Vp)+row2(v1,Vm),row2(Vp,Vp)+row2(Vm,Vm),row2(Vp,Vm),row1(v0),sc(14),row2(v0,v1),row2(v0,Vp)+row2(v0,Vm),row1(v1),row1(Vp)+row1(Vm),sc(15)]
    return [row2(v0,v0),row2(v1,v1),row2(v1,Vp),row2(v1,Vm),row2(Vp,Vp),row2(Vp,Vm),row2(Vm,Vm),row1(v0),sc(14),row2(v0,v1),row2(v0,Vp),row2(v0,Vm),row1(v1),row1(Vp),row1(Vm),sc(15)]
def fieldcoeffs(C,gi,z,m,De,flds=None):
    """returns K[g][k,e,f,M]: g power of (G R), k as in the static solver: u,u_z,u_s,u_zz,u_zs,u_ss"""
    F=basis(m,De); D=duals(m,z); idx=range(len(F)) if flds is None else flds; n=len(idx); M=len(z); K=np.zeros((3,6,n,n,M),complex)
    pf=np.r_[-.5*np.ones(10),np.ones(6)]
    for jf,f in enumerate(idx):
        nm,comp,ks,_=F[f]; Y=np.zeros((3,6,16,M),complex)
        for c,t in comp.items():
            p=T(t);pz=p.d();pzz=pz.d(); p,pz,pzz=p.ev(z),pz.ev(z),pzz.ev(z); im=1j*m
            C0,Ct,Cs,Cz,Cp=[C[:,c,k] for k in range(5)]; g=lambda a,b:gi[a,b]
            Y[0,0]+=C0*p+Cs*ks*p+Cz*pz+Cp*im*p; Y[0,1]+=Cz*p; Y[0,2]+=Cs*p; Y[1,0]+=Ct*p
            q=np.zeros((16,1)); q[c]=pf[c]
            Y[2,0]+=q*g(0,0)*p; Y[0,0]+=q*(g(1,1)*ks*ks*p+2*g(1,2)*ks*pz+g(2,2)*pzz-g(3,3)*m*m*p)
            Y[0,1]+=q*(2*g(1,2)*ks*p+2*g(2,2)*pz); Y[0,2]+=q*(2*ks*g(1,1)*p+2*g(1,2)*pz); Y[0,3]+=q*g(2,2)*p; Y[0,4]+=q*2*g(1,2)*p; Y[0,5]+=q*g(1,1)*p
        for je,e in enumerate(idx): K[:,:,je,jf]=np.einsum('cm,gkcm->gkm',D[e],Y)
    im=np.abs(K.imag).max()/np.abs(K).max(); return K.real,im
if __name__=='__main__':
    rng=np.random.default_rng(0); M=5; z=rng.uniform(.2,.9,M); De=2.; q=1.9
    # random background (not on shell) checks against the static solver
    v=rng.normal(size=(6,7,M))*.1; v[0,[0,1,2,4]]+=1; from pde_orig import eqs
    B=bgjets(z,v,De); gi,G,dG,_=chris(B['g'],B['dg'],B['dd'])
    # reference AdS
    v0=np.zeros((6,7,M)); v0[0,[0,1,2,4]]=1; Bz=bgjets(z,v0,De); _,G0,dG0,_=chris(Bz['g'],Bz['dg'],Bz['dd'])
    e=E4(B,G0,dG0,q,De*(De-3)); F0,_=eqs(z,v,q,De); o=1-z*z
    mine=np.array([-e[0][0,0]*z*z,e[0][1,1]*z*z,e[0][2,2]*o*z*z,e[0][1,2]*z*z,e[0][3,3]/o*z*z,e[1][0],e[2]/z**(De-1)]); print('against static solver',np.abs(mine-F0).max(),np.abs(F0).max())
    # second-derivative coefficients
    C,gi,_=coeffs(B,q,De*(De-3)); eps=1e-30; err=0
    for f in (0,2,8,11,13,15):
        for a,b in ((0,0),(1,2),(3,3),(0,3)):
            J=dict(B); key='dd' if f<10 else 'ddA' if f<14 else ('ddr' if f==14 else 'ddi'); X=B[key].astype(complex); L=[SY[f],SY[f][::-1]] if f<10 else [(f-10,)] if f<14 else [()]
            for l in set(L):
                for p in {(a,b),(b,a)}: X[l+p]+=1j*eps
            J[key]=X; y=pack(E4(J,G,dG,q,De*(De-3))).imag/eps; t=np.zeros_like(y); t[f]=(-.5 if f<10 else 1.)*gi[a,b]*(1 if a==b else 2); err=max(err,np.abs(y-t).max())
    print('principal part error',err)
