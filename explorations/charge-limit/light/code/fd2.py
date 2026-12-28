# 2D Einstein-DeTurck solver: same equations as pde_orig.eqs (checked in eqcheck.py), new discretisation.
# metric: 1/z^2[-Q0 dt^2/R^2+Q1 ds^2+2 Q3 ds dz+Q2 dz^2/(1-z^2)+(1-z^2)Q4 dphi^2], R=sqrt(r^2+Z^2), z=cos(theta)=Z/R, A_t=Q5/R, Phi=z^(De-1) Q6
# radial: s=-ln(R), grid y (R=y sqrt(2-y^2)/(1-y^2)) with adaptive node density, 9-point finite differences.
# angle: theta=(pi/2) sinh(al v)/sinh(al), even Chebyshev in v (clusters at the axis). Banded LU.
import os
os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'  # two threads are slower on the shared box; run 2 processes at most
import numpy as np
import scipy.linalg as sla
from pde_orig import eqs, kret, lag
from scipy.interpolate import BarycentricInterpolator
nf=7
def ge(D,B):
    return sla.lu_solve(sla.lu_factor(np.asfortranarray(D),check_finite=False),np.asfortranarray(B),check_finite=False)
def fornberg(x0,x,m):
    n=len(x); c=np.zeros((n,m+1)); c1=1.;c4=x[0]-x0;c[0,0]=1.
    for i in range(1,n):
        mn=min(i,m);c2=1.;c5=c4;c4=x[i]-x0
        for j in range(i):
            c3=x[i]-x[j];c2*=c3
            if j==i-1:
                for k in range(mn,0,-1): c[i,k]=c1*(k*c[i-1,k-1]-c5*c[i-1,k])/c2
                c[i,0]=-c1*c5*c[i-1,0]/c2
            for k in range(mn,0,-1): c[j,k]=(c4*c[j,k]-k*c[j,k-1])/c3
            c[j,0]=c4*c[j,0]/c3
        c1=c2
    return c
def ygrid(ny,y0=.5,w=.1,A=0.,end=1.):
    # node density 1 + A/(1+((y-y0)/w)^2) + end*(clustering at both ends)
    Y=np.linspace(0,1,20001); d=1+A/(1+((Y-y0)/w)**2)+end*(np.exp(-Y/.08)+np.exp(-(1-Y)/.08))
    c=np.r_[0,np.cumsum((d[1:]+d[:-1])/2)]; c/=c[-1]; from scipy.interpolate import CubicSpline
    y=CubicSpline(c,Y)(np.linspace(0,1,ny)); y[0]=0;y[-1]=1; return y
PW=float(os.environ.get('YPW','1'))   # R=y sqrt(2-y^2)/(1-y^2)^PW : PW=2 makes tails like R^(-1/2) smooth at the horizon
def Rof(y,p):
    with np.errstate(divide='ignore'): return y*np.sqrt(2-y*y)/(1-y*y)**p
def gof(y,p):   # dy/dlnR and its y derivative
    x=y*y; N=1+(p-1)*x*(2-x); A=y*(2-x)*(1-x)/2; return A/N,((2-9*x+5*x*x)/2)/N-A/N**2*(p-1)*(4*y-4*y**3)
def ysrc(y,p,p0):   # y on map p0 with the same R as y on map p
    if p==p0: return y
    u=np.linspace(0,1,40001)[1:-1]; u=np.concatenate([u,1-np.logspace(-5,-12,400)]); u.sort(); o=np.array(y,float); m=(y>0)&(y<1); o[m]=np.interp(np.log(Rof(y[m],p)),np.log(Rof(u,p0)),u); return o
class G2:
    hw=4
    def __init__(s,nt,y,De,q,al=1.5,prof=lambda R:(1+R*R)**-4.):
        s.nt,s.ny,s.De,s.q,s.al=nt,len(y),De,q,al; s.y=y
        N=2*nt-1; vf=np.cos(np.pi*np.arange(N+1)/N); Dv=lag(vf); D2=Dv@Dv
        fold=lambda M:(M[:nt,:nt]+M[:nt,::-1][:,:nt])
        s.v=vf[:nt]; D1=fold(Dv); D2=fold(D2); sh=np.sinh(al)
        th=np.pi/2*np.sinh(al*s.v)/sh; t1=np.pi/2*al*np.cosh(al*s.v)/sh; t2=np.pi/2*al**2*np.sinh(al*s.v)/sh
        Dt=D1/t1[:,None]; Dtt=D2/t1[:,None]**2-(t2/t1**3)[:,None]*D1
        s.th=th; sn=np.sin(th); s.z=np.cos(th); s.z[0]=0.
        s.Dz=-Dt/sn[:,None]; s.Dzz=Dtt/sn[:,None]**2-(np.cos(th)/sn**3)[:,None]*Dt; s.Dt=Dt
        s.pw=PW; s.R=Rof(y,PW)
        g,gp=gof(y,PW)
        s.st=[]; h=s.hw; ny=s.ny
        for i in range(ny):
            lo,hi=max(0,i-h),min(ny-1,i+h); c=fornberg(y[i],y[lo:hi+1],2)
            s.st.append((lo,hi,-c[:,1]*g[i],c[:,2]*g[i]**2+c[:,1]*g[i]*gp[i]))
        with np.errstate(all='ignore'): s.mu=np.where(np.isinf(s.R),0,s.R*prof(np.where(np.isinf(s.R),1,s.R)))
        # axis extrapolation weights (v=0) for even functions
        w=np.array([1/np.prod(4*(vf[i]-np.delete(vf,i))) for i in range(N+1)]); L=w/(0-vf); L/=L.sum(); s.wax=L[:nt]+L[::-1][:nt]
        s.shape=(ny,nt,nf); s.n=ny*nt*nf
    def ads(s): U=np.zeros(s.shape); U[...,[0,1,2,4]]=1; return U
    def dbc(s,a):
        T=s.ads(); T[...,5]=a*s.mu[:,None]; T[0,:,5]=0; return T
    def ds(s,U):
        U1=np.empty_like(U);U2=np.empty_like(U)
        for i,(lo,hi,c1,c2) in enumerate(s.st):
            U1[i]=np.tensordot(c1,U[lo:hi+1],1); U2[i]=np.tensordot(c2,U[lo:hi+1],1)
        return U1,U2
    def jets(s,U):
        U1,U2=s.ds(U); Z=lambda M,F:np.einsum('ij,kjf->kif',M,F)
        J=np.array([U,Z(s.Dz,U),U1,Z(s.Dzz,U),Z(s.Dz,U1),U2])   # (6,ny,nt,nf)
        return J
    def F(s,U,a,jac=False):
        J=s.jets(U); v=np.moveaxis(J[:,1:-1,1:],3,1).reshape(6,nf,-1); z=np.tile(s.z[1:],s.ny-2)
        F0,d=eqs(z,v,s.q,s.De); R=U-s.dbc(a); R[1:-1,1:]=np.moveaxis(F0.reshape(nf,s.ny-2,s.nt-1),0,2)
        if not jac: return R,d
        M=v.shape[2]; c=np.zeros((6,nf,nf,M)); h=1e-30; gi=d['gi']; iz2=1/z**2; o=1-z*z
        # second derivatives: principal part is -1/2 g^{cd} d_c d_d g_ab (DeTurck), +g^{cd} d_c d_d for A_t and Phi; checked against complex step in t2.py
        pn=[-.5*np.ones(M),-.5*np.ones(M),-.5*np.ones(M),-.5*np.ones(M),-.5*np.ones(M),np.ones(M),np.ones(M)]
        for e in range(nf): c[3,e,e]=pn[e]*gi[2,2]; c[5,e,e]=pn[e]*gi[1,1]; c[4,e,e]=2*pn[e]*gi[1,2]
        CH=300
        for b in range(0,M,CH):
            sl=slice(b,b+CH); vc=v[:,:,sl].astype(complex)
            for k in range(3):
                for f in range(nf):
                    vc[k,f]+=1j*h; c[k,:,f,sl]=eqs(z[sl],vc,s.q,s.De)[0].imag/h; vc[k,f]-=1j*h
        return R,d,c.reshape(6,nf,nf,s.ny-2,s.nt-1)
    def rowblocks(s,c,i):
        """list of (j,B) block row i of the Jacobian"""
        nb=s.nt*nf; nt=s.nt; I1=np.eye(nt)[1:]
        if i in(0,s.ny-1): return [(i,np.eye(nb))]
        lo,hi,c1,c2=s.st[i]; C=c[:,:,:,i-1]
        A_s=C[2][:,:,:,None]*I1+C[4][:,:,:,None]*s.Dz[1:]; A_ss=C[5][:,:,:,None]*I1
        A_0=C[0][:,:,:,None]*I1+C[1][:,:,:,None]*s.Dz[1:]+C[3][:,:,:,None]*s.Dzz[1:]; out=[]
        for b in range(lo,hi+1):
            M=c1[b-lo]*A_s+c2[b-lo]*A_ss
            if b==i: M=M+A_0
            B=np.zeros((nb,nb)); B[nf:]=np.transpose(M,(2,0,3,1)).reshape(nb-nf,nb)
            if b==i: B[:nf,:nf]=np.eye(nf)
            out.append((b,B))
        return out
    def btsolve(s,c,RHS):
        """block tridiagonal elimination with superblocks of hw rows; row-equilibrated, partial pivoting inside blocks"""
        nb=s.nt*nf; h=s.hw; ed=list(range(0,s.ny,h))+[s.ny]; 
        if ed[-1]-ed[-2]<h and len(ed)>2: ed.pop(-2)
        nB=len(ed)-1; RHS=RHS.copy(); own=np.zeros(s.ny,int)
        for k in range(nB): own[ed[k]:ed[k+1]]=k
        X=[];Ys=[];pU=None;pY=None
        for k in range(nB):
            m=(ed[k+1]-ed[k])*nb; D=np.zeros((m,m)); L=np.zeros((m,(ed[k]-ed[k-1])*nb)) if k else None; U=np.zeros((m,(ed[k+2]-ed[k+1])*nb)) if k<nB-1 else None
            for i in range(ed[k],ed[k+1]):
                r=(i-ed[k])*nb
                for j,B in s.rowblocks(c,i):
                    o=own[j]; T=D if o==k else (L if o<k else U); q=(j-ed[o])*nb; T[r:r+nb,q:q+nb]=B
            y=RHS[ed[k]*nb:ed[k+1]*nb]
            sc=1/np.abs(D).max(1); D*=sc[:,None]; y=y*sc[:,None]
            if U is not None: U*=sc[:,None]
            if k: L*=sc[:,None]; D-=L@pU; y=y-L@pY
            if U is not None: Z=ge(D,np.hstack([U,y])); pU=Z[:,:U.shape[1]]; pY=Z[:,U.shape[1]:]; X.append(pU)
            else: pY=ge(D,y)
            Ys.append(pY)
        for k in range(nB-2,-1,-1): Ys[k]=Ys[k]-X[k]@Ys[k+1]
        return np.vstack(Ys)
    def lin(s,U,a,rhs=()):
        """returns R, solutions of J X = [-R, -dF/da, *rhs]"""
        R,d,c=s.F(U,a,True)
        Fa=np.zeros(s.shape); T=(s.dbc(1.)-s.dbc(0.)); Fa[0]=-T[0];Fa[-1]=-T[-1];Fa[:,0]=-T[:,0]
        B=np.stack([-R.ravel(),-Fa.ravel()]+list(rhs),1); X=s.btsolve(c,B)
        return R,[X[:,k].reshape(s.shape) for k in range(X.shape[1])]
    def newton(s,U,a,con=None,itmax=12,tol=1e-8,verb=0,cap=1.):
        """con=(w,alpha,val): impose <w,U>+alpha*a=val with a free"""
        U=U.copy(); sts=[]
        for it in range(itmax):
            R,X=s.lin(U,a)
            if con is None: dU=X[0];da=0.
            else:
                w,al,val=con; da=(val-(w*U).sum()-al*a-(w*X[0]).sum())/((w*X[1]).sum()+al); dU=X[0]+da*X[1]
            st=max(np.abs(dU).max(),abs(da)); f=min(1,cap/st); U+=f*dU;a+=f*da; sts.append(st)
            if verb: print('   it',it,'step %.2e res %.2e a %.6f'%(st,np.abs(R).max(),a),flush=True)
            if not np.isfinite(st) or st>1e3: return None
            if st<tol or (it>2 and st<1e-6 and st>.2*sts[-2]): s.T=X[1]; return U,a
        return None
    def ax(s,F): return F@s.wax if F.ndim==2 else np.einsum('ijf,j->if',F,s.wax)
    def diag(s,U,a):
        _,d=s.F(U,a); K=kret(d).reshape(s.ny-2,s.nt-1); A=s.ax(U); R=s.R[1:-1]
        xi=np.abs(d['xi2']).max(); i=np.argmax(np.abs(A[:,6])); 
        N=np.sqrt(np.abs(A[1:-1,0])) # N/eta^... sqrt(-gtt)=eta*sqrtQ0/z -> on axis height H: eta=1/?? see note
        return dict(a=a,xi2=xi,Kmax=K.max(),Kpos=R[np.unravel_index(K.argmax(),K.shape)[0]],Phimax=A[:,6].max(),Phipos=s.R[A[:,6].argmax()],Q0min=U[...,0].min(),Q0ax=A[:,0].min(),R0=s.R[A[:,0].argmin()],Q1ax=A[:,1].max(),Pc=np.abs(A[:,6]).max())
def regrid(s,U,t):
    """interpolate solution U on grid s to grid t (spectral in v, local 9pt in y)"""
    from numpy.polynomial import chebyshev as Ch
    nt=s.nt;N=2*nt-1; vf=np.cos(np.pi*np.arange(N+1)/N)
    # theta target -> v source
    v2=np.arcsinh(t.th*2/np.pi*np.sinh(s.al))/s.al; W=np.zeros((t.nt,N+1)); w=np.array([1/np.prod(4*(vf[i]-np.delete(vf,i))) for i in range(N+1)])
    for i,v in enumerate(v2):
        d=v-vf
        if np.abs(d).min()<1e-14: W[i,np.abs(d).argmin()]=1
        else: L=w/d; W[i]=L/L.sum()
    W=W[:,:nt]+W[:,::-1][:,:nt]
    V=np.einsum('ij,kjf->kif',W,U); O=np.empty((t.ny,t.nt,nf))
    for i,y in enumerate(ysrc(t.y,t.pw,s.pw)):
        k=np.clip(np.searchsorted(s.y,y)-4,0,s.ny-8); O[i]=np.tensordot(fornberg(y,s.y[k:k+8],0)[:,0],V[k:k+8],1)
    return O
