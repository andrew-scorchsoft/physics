# Full 2D static axisymmetric solver, Einstein-DeTurck, independent of the 1D code.
# ds2 = 1/z^2 [ -eta^2 Q0 dt^2 + Q1 ds^2 + 2 Q3 ds dz + Q2 dz^2/(1-z^2) + (1-z^2) Q4 dphi^2 ], s=ln eta, z=cos(theta), A=eta Q5 dt, Phi=z^(De-1) Q6
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
import numpy as np, scipy.linalg as sl
nf=7
def lag(x):
    n=len(x); w=np.array([1/np.prod(4*(x[i]-np.delete(x,i))) for i in range(n)])
    D=np.array([[w[j]/w[i]/(x[i]-x[j]) if i!=j else 0 for j in range(n)] for i in range(n)]); D-=np.diag(D.sum(1)); return D
def radau(n):  # nodes on [0,1) including 0, clustered at both ends, excluding 1 ; index 0 is z=0
    k=np.arange(n); return (1-np.cos(2*np.pi*k/(2*n-1)))/2
def eqs(z,v,q,De):
    """v: (6,nf,M): f,f_z,f_s,f_zz,f_zs,f_ss. coordinates (t,s,z,phi), evaluated at eta=1. returns (nf,M)"""
    M=len(z); ty=v.dtype; o=1-z*z
    def jet(p,dz,dzz,ks,f):  # product pref(z) e^{ks s} * Q_f -> value, first (4), second (4,4)
        F,Fz,Fs,Fzz,Fzs,Fss=[v[k,f] for k in range(6)]
        val=p*F; d1=np.zeros((4,M),ty); d2=np.zeros((4,4,M),ty)
        d1[1]=p*(Fs+ks*F); d1[2]=dz*F+p*Fz
        d2[1,1]=p*(Fss+2*ks*Fs+ks*ks*F); d2[2,2]=dzz*F+2*dz*Fz+p*Fzz; d2[1,2]=d2[2,1]=dz*(Fs+ks*F)+p*(Fzs+ks*Fz)
        return val,d1,d2
    iz2=(z**-2,-2*z**-3,6*z**-4)
    p2=1/(z*z*o); d=2*z-4*z**3; p2z=-d*p2**2; p2zz=-(2-12*z*z)*p2**2+2*d*d*p2**3
    pr={(0,0):(-iz2[0],-iz2[1],-iz2[2],2,0),(1,1):(*iz2,0,1),(2,2):(p2,p2z,p2zz,0,2),(1,2):(*iz2,0,3),(3,3):(iz2[0]-1,iz2[1],iz2[2],0,4)}
    def met(vv,ref=False):
        g=np.zeros((4,4,M),ty);dg=np.zeros((4,4,4,M),ty);dd=np.zeros((4,4,4,4,M),ty)
        for (a,b),(p,dz,dzz,ks,f) in pr.items():
            if ref:
                if a!=b: continue
                V=p*1.; D1=np.zeros((4,M),ty);D2=np.zeros((4,4,M),ty); D1[1]=ks*p;D1[2]=dz;D2[1,1]=ks*ks*p;D2[2,2]=dzz;D2[1,2]=D2[2,1]=ks*dz
            else: V,D1,D2=jet(p,dz,dzz,ks,f)
            for (i,j) in {(a,b),(b,a)}: g[i,j]=V;dg[i,j]=D1;dd[i,j]=D2
        return g,dg,dd     # dg[a,b,c]=d_c g_ab
    def geom(g,dg,dd):
        gi=np.zeros_like(g); det=g[1,1]*g[2,2]-g[1,2]**2
        gi[0,0]=1/g[0,0];gi[3,3]=1/g[3,3];gi[1,1]=g[2,2]/det;gi[2,2]=g[1,1]/det;gi[1,2]=gi[2,1]=-g[1,2]/det
        L=.5*(np.einsum('dbc...->dbc...',dg)+np.einsum('dcb...->dbc...',dg)-np.einsum('bcd...->dbc...',dg)) # L_dbc
        G=np.einsum('ad...,dbc...->abc...',gi,L)
        dL=.5*(np.einsum('dbce...->dbce...',dd)+np.einsum('dcbe...->dbce...',dd)-np.einsum('bcde...->dbce...',dd))
        dgi=-np.einsum('ap...,pqe...,qd...->ade...',gi,dg,gi)
        dG=np.einsum('ade...,dbc...->abce...',dgi,L)+np.einsum('ad...,dbce...->abce...',gi,dL)
        return gi,G,dG,dgi
    g,dg,dd=met(v); gi,G,dG,dgi=geom(g,dg,dd)
    gb,dgb,ddb=met(v,True); _,Gb,dGb,_=geom(gb,dgb,ddb)
    Ric=np.einsum('abda...->bd...',dG)*0
    Ric=np.einsum('abdc...->abdc...',dG)
    Ric=np.einsum('abda...->bd...',dG)-np.einsum('abad...->bd...',dG)+np.einsum('aae...,ebd...->bd...',G,G)-np.einsum('ade...,eba...->bd...',G,G)
    C=G-Gb; xi=np.einsum('cd...,acd...->a...',gi,C)
    dxi=np.einsum('cde...,acd...->ae...',dgi,C)+np.einsum('cd...,acde...->ae...',gi,dG-dGb)
    # nabla_a xi_b symmetrised = 1/2 Lie_xi g
    Lie=.5*(np.einsum('c...,abc...->ab...',xi,dg)+np.einsum('cb...,ca...->ab...',g,dxi)+np.einsum('ac...,cb...->ab...',g,dxi))
    At,dA,ddA=jet(1.+0*z,0*z,0*z,1,5)
    P=z**(De-1.); Ph,dP,ddP=jet(P,(De-1.)*z**(De-2.),(De-1.)*(De-2.)*z**(De-3.),0,6)
    F=np.zeros((4,4,M),ty); F[1,0]=dA[1];F[0,1]=-dA[1];F[2,0]=dA[2];F[0,2]=-dA[2]
    FF=np.einsum('ac...,bd...,cd...->ab...',F,F,gi); F2=np.einsum('ab...,ab...->...',FF,gi)
    m2=De*(De-3)
    S=2*(FF-g*F2/4)+4*np.einsum('a...,b...->ab...',dP,dP)+2*m2*g*Ph**2; S[0,0]+=4*q*q*At**2*Ph**2
    E=Ric+3*g-Lie-S
    # Maxwell: nabla^a F_{a t} = 2 q^2 A_t Phi^2 ; F_{at}=d_a A
    # nabla_c F_{at}=d_c d_a A - G^e_ca F_et - G^e_ct F_ae
    mx=np.einsum('ca...,ca...->...',gi,ddA)-np.einsum('ca...,eca...,e...->...',gi,G,dA)-np.einsum('ca...,ec...,ae...->...',gi,G[:,:,0],F)-2*q*q*At*Ph**2
    # term a,c with t: ddA has only s,z comps; F_tt=0, contraction g^tt nabla_t F_tt = g^tt(-G^e_tt F_et - G^e_tt F_te)=0 included by symmetry
    kg=np.einsum('ca...,ca...->...',gi,ddP)-np.einsum('ca...,eca...,e...->...',gi,G,dP)-(m2+q*q*At**2*gi[0,0])*Ph
    out=np.array([-E[0,0],E[1,1],E[2,2]*o,E[1,2],E[3,3]/o,mx,kg/P])*1.
    out[:5]*=z*z
    return out,dict(xi2=np.einsum('a...,ab...,b...->...',xi,g,xi),F2=F2,Phi=Ph,Rtr=np.einsum('ab...,ab...->...',Ric,gi),G=G,dG=dG,g=g,gi=gi)
def kret(d):
    G,dG,g,gi=d['G'],d['dG'],d['g'],d['gi']
    R=np.einsum('abdc...->abcd...',dG)-np.einsum('abcd...->abcd...',dG)+np.einsum('ace...,ebd...->abcd...',G,G)-np.einsum('ade...,ebc...->abcd...',G,G)
    Rl=np.einsum('ae...,ebcd...->abcd...',g,R); Ru=np.einsum('bf...,cg...,dh...,afgh...->abcd...',gi,gi,gi,R)
    return np.einsum('abcd...,abcd...->...',Rl,Ru)
class S2:
    def __init__(s,nz,ny,De,q,m=0,prof=None):
        s.nz,s.De,s.q=nz,De,q; s.zz=radau(nz); Dz=lag(s.zz)
        if ny==1: s.y=np.array([1.]); Ds=np.zeros((1,1)); s.R=np.array([np.inf]); 
        else:
            s.y=(1-np.cos(np.pi*np.arange(ny)/(ny-1)))/2; Dy=lag(s.y); s.y2=s.y
            Ds=-(s.y*(2-s.y**2)*(1-s.y**2)/2)[:,None]*Dy
            with np.errstate(divide='ignore'): s.R=s.y*np.sqrt(2-s.y**2)/(1-s.y**2)
            if m:
                Ds=-(s.y*(1-s.y)/(1-s.y+m*s.y))[:,None]*Dy
                with np.errstate(divide='ignore'): s.R=s.y/(1-s.y)**m
        s.ny=ny; Iz=np.eye(nz); Iy=np.eye(ny)
        s.ops=[np.eye(nz*ny),np.kron(Iy,Dz),np.kron(Ds,Iz),np.kron(Iy,Dz@Dz),np.kron(Ds,Dz),np.kron(Ds@Ds,Iz)]
        s.Z=np.tile(s.zz,ny); s.Y=np.repeat(s.y,nz); s.M=nz*ny
        s.frac=np.where(np.isinf(s.R),1.,s.R/np.sqrt(1+np.where(np.isinf(s.R),0,s.R)**2)); s.frac=s.frac if prof is None else np.where(np.isinf(s.R),0.,np.where(np.isinf(s.R),0,s.R)*prof(np.where(np.isinf(s.R),1,s.R)))   # R/sqrt(1+R^2)
        s.bd=s.Z==0; s.uv=(s.Y==0); s.dir=s.bd|s.uv; s.it=np.where(~s.dir)[0]; s.bi=np.where(s.dir)[0]
    def ads(s): 
        U=np.zeros((nf,s.M)); U[[0,1,2,4]]=1; return U
    def dirvals(s,a):
        U=s.ads(); U[5]=a*np.repeat(s.frac,s.nz) ; U[5][s.uv]=0; return U
    def jets(s,U): return np.array([[op@U[f] for f in range(nf)] for op in s.ops])
    def FJ(s,U,a,jac=True):
        v=s.jets(U)[:,:,s.it]; z=s.Z[s.it]; m=len(s.it)
        F0,d=eqs(z,v,s.q,s.De); R=np.zeros((nf,s.M)); R[:,s.it]=F0; T=s.dirvals(a); R[:,s.bi]=(U-T)[:,s.bi]
        if not jac: return R,d
        J=np.zeros((nf,s.M,nf,s.M)); h=1e-30; vc=v.astype(complex)
        for k in range(6):
            if s.ny==1 and k in(2,4,5): continue
            for f in range(nf):
                vc[k,f]+=1j*h; Fc,_=eqs(z,vc,s.q,s.De); vc[k,f]-=1j*h; c=Fc.imag/h
                for e in range(nf):
                    if np.any(c[e]): J[e,s.it,f,:]+=c[e][:,None]*s.ops[k][s.it]
        for f in range(nf): J[f,s.bi,f,s.bi]=1
        return R,J.reshape(nf*s.M,nf*s.M)
    def solve(s,U,a,itmax=20,tol=1e-9,verb=0,extra=None):
        """extra=(index,val): fix U.flat[index]=val and let a float"""
        U=U.copy(); n=nf*s.M
        for it in range(itmax):
            R,J=s.FJ(U,a)
            if extra is None: dU=sl.solve(J,-R.ravel(),overwrite_a=True,check_finite=False); da=0
            else:
                Fa=np.zeros((nf,s.M)); Fa[5][s.bi]=-(s.dirvals(1.)[5]-s.dirvals(0.)[5])[s.bi]
                X=sl.solve(J,np.c_[-R.ravel(),-Fa.ravel()],overwrite_a=True); i,val=extra
                da=(val-U.flat[i]-X[i,0])/X[i,1]; dU=X[:,0]+da*X[:,1]
            st=max(np.abs(dU).max(),abs(da)); f=min(1,.7/st); U+=f*dU.reshape(U.shape); a+=f*da
            if verb: print('  it',it,'step %.2e res %.2e a %.6f'%(st,np.abs(R).max(),a),flush=True)
            if not np.isfinite(st) or st>1e4: return None
            if st<tol: return U,a
        return (U,a) if st<1e-6 else None
    def info(s,U,a):
        _,d=s.FJ(U,a,False); K=kret(d); z=s.Z[s.it]; nz1=s.nz-1
        return dict(xi2=np.abs(d['xi2']).max(),K=K,trace=np.abs(d['Rtr']+12-4*0).max(),d=d,z=z,y=s.Y[s.it])
