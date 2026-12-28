# Method B: multi-domain Chebyshev collocation + Newton, gauge ds2=-h dt2+dl2/h+r2 dOm, t=ln(1+l/a). No shooting inside.
import os; os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
def cheb(n):
    x=np.cos(np.pi*np.arange(n+1)/n)[::-1]; c=np.r_[2,np.ones(n-1),2]*(-1)**np.arange(n+1)
    X=np.tile(x,(n+1,1)).T; dX=X-X.T; D=np.outer(c,1/c)/(dX+np.eye(n+1)); return D-np.diag(D.sum(1)),x
def res(U,q,a,m2):
    r,rt,rtt,H,Ht,Htt,A,At,Att,f,ft,ftt=U
    b=a*a*q*q*A*A*f*f
    return [rtt-rt+2*r*(ft*ft+b/H**2),
      r*(2*H+3*Ht+Htt)+2*rt*(2*H+Ht)-r*(a*a*(6-4*m2*f*f)+8*b/H+2*(A+At)**2),
      r*(Att+At)+2*rt*(A+At)-2*r*q*q*a*a*A*f*f/H,
      r*(H*(ftt-ft)+(2*H+Ht)*ft)+2*H*rt*ft-r*a*a*(m2-q*q*A*A/H)*f]
class Sol:
    def __init__(s,De,a,edges,n):
        s.De=De;s.a=a;s.e=np.array(edges,float);s.n=n;s.M=len(edges)-1;D,x=cheb(n)
        s.t=np.concatenate([(s.e[i]+s.e[i+1])/2+(s.e[i+1]-s.e[i])/2*x for i in range(s.M)])
        s.D1=sp.block_diag([D*2/(s.e[i+1]-s.e[i]) for i in range(s.M)],format='csr'); s.D2=(s.D1@s.D1).tocsr(); s.N=len(s.t); s.u=None; s.free=False
    def F(s,u,q): return [u[0],s.D1@u[0],s.D2@u[0],u[1],s.D1@u[1],s.D2@u[1],u[2],s.D1@u[2],s.D2@u[2],u[3],s.D1@u[3],s.D2@u[3]]
    def tail(s,z,q):
        # nu is an unknown fixed by nu^2=1/4+m_eff^2 L2^2; nu>0 is the fast (normalisable) fall-off, nu<0 the slow one
        r,rt,H,A,f,ft,nu=z; m2=s.De*(s.De-3); a=s.a; D=.5+nu
        if s.free: # marginal throat nu=0: scalar tail rho^-1/2 (C+D ln rho) with D free
            S=-ft/f; return nu, rt-2*r*(S*S+a*a*q*q*A*A/H**2)/(2*S+1)*f*f, nu*nu-.25-a*a*(m2-q*q*A*A/H)/H
        return ft+D*f, rt-2*r*(D*D+a*a*q*q*A*A/H**2)/(2*D+1)*f*f, nu*nu-.25-a*a*(m2-q*q*A*A/H)/H
    def solve(s,u,q,nu,mode,val,tol=1e-10,maxit=40,verb=0):
        """mode 'phi0': fix phi0=val, q unknown;  mode 'q': fix q=val; mode 'r': fix throat radius"""
        N=s.N;n1=s.n+1;m2=s.De*(s.De-3);u=u.copy();I=sp.identity(N,format='csr');ops=[I,s.D1,s.D2]
        bd=np.zeros(N,bool);bd[0::n1]=True;bd[s.n::n1]=True;inn=np.where(~bd)[0]
        for it in range(maxit):
            U=s.F(u,q);R0=res(U,q,s.a,m2);h=1e-30;J=[[None]*4 for _ in range(4)];jq=[r.imag/h for r in res([x+0j for x in U],q+1j*h,s.a,m2)]
            for k in range(12):
                V=[x+0j for x in U];V[k]=V[k]+1j*h;d=res(V,q,s.a,m2)
                for e in range(4):
                    c=np.asarray(d[e]).imag/h+np.zeros(N);t=sp.diags(c)@ops[k%3];J[e][k//3]=t if J[e][k//3] is None else J[e][k//3]+t
            rows=[];rhs=[];qcol=[];ncol=[]
            def add(bl,rr,qq,nn=0.): rows.append(sp.hstack(bl,format='csr'));rhs.append(np.atleast_1d(rr));qcol.append(np.atleast_1d(qq));ncol.append(np.zeros(len(rhs[-1]))+nn)
            Z=sp.csr_matrix((1,N))
            for e in range(4): add([J[e][k][inn] for k in range(4)],R0[e][inn],jq[e][inn])
            L=np.arange(1,s.M)*n1-1;Rr=L+1
            for k in range(4):
                for o,X in ((I,u[k]),(s.D1,s.D1@u[k])):
                    if s.M>1:
                        bl=[sp.csr_matrix((s.M-1,N))]*4;bl[k]=o[L]-o[Rr];add(bl,X[L]-X[Rr],np.zeros(s.M-1))
            for e in (1,2,3): add([J[e][k][[0]] for k in range(4)],R0[e][0],jq[e][0])
            def one(k,o,row,v,c=1.,nn=0.,qq=0.): bl=[Z]*4;bl[k]=c*o[[row]];add(bl,v,qq,nn)
            one(0,I,0,u[0][0]);one(0,s.D1,0,U[1][0]-s.a);one(1,I,0,u[1][0]-1)
            idx=[0,1,3,6,9,10];z=[U[i][-1]+0j for i in idx]+[nu+0j];t0=s.tail(z,q);tq=s.tail(z,q+1j*h);G=[]
            for i in range(7): z2=list(z);z2[i]=z2[i]+1j*h;G.append([v.imag/h for v in s.tail(z2,q)])
            for w in range(3):
                bl=[Z,Z,Z,Z]
                for i,ix in enumerate(idx): bl[ix//3]=bl[ix//3]+G[i][w]*ops[ix%3][[N-1]]
                add(bl,t0[w].real,tq[w].imag/h,G[6][w])
            if mode=='phi0': one(3,I,0,u[3][0]-val)
            elif mode=='q': add([Z]*4,q-val,1.)
            elif mode=='r': one(0,I,N-1,u[0][-1]-val)
            elif mode=='nu': add([Z]*4,nu-val,0.,1.)
            elif mode=='arc': # val=(tangent (tr,tn,tq), (lnr,nu,q)_0, ds)
                T,X0,ds=val;rr=u[0][-1];p0=u[3][0];bl=[T[0]/rr*I[[N-1]],Z,Z,T[3]/p0*I[[0]]];add(bl,T[0]*(np.log(rr)-X0[0])+T[1]*(nu-X0[1])+T[2]*(q-X0[2])/s.De+T[3]*(np.log(p0)-X0[3])-ds,T[2]/s.De,T[1])
            A=sp.vstack(rows).tocsr();A=sp.hstack([A,sp.csr_matrix(np.c_[np.concatenate(qcol),np.concatenate(ncol)])],format='csc');b=np.concatenate(rhs)
            sc=1/np.maximum(abs(A).max(axis=1).toarray().ravel(),1e-300);A=sp.diags(sc)@A
            dx=-sl.spsolve(A.tocsc(),b*sc,permc_spec='COLAMD');du=dx[:-2].reshape(4,N);nm=max(np.abs(du[k]).max()/(np.abs(u[k]).max()) for k in range(4));nm=max(nm,abs(dx[-2]/q),abs(dx[-1]))
            if not np.isfinite(nm): return None
            w=min(1,.3/nm) if nm>.3 else 1.
            u=u+w*du;q=q+w*dx[-2];nu=nu+w*dx[-1]
            if verb: print(it,nm,q/s.De,u[3][0],u[0][-1])
            if nm<tol: s.u=u;s.q=q;s.nu=nu;s.err=nm;return s
            if nm>1e8: return None
        if nm<1e-7: s.u=u;s.q=q;s.nu=nu;s.err=nm;return s
        return None
    def check(s):
        U=s.F(s.u,s.q);r,rt,_,H,Ht,_,A,At,_,f,ft,_=U;a=s.a;m2=s.De*(s.De-3);q=s.q
        T=[1+0*r,3*r*r,-r*rt*(2*H+Ht)/a**2,-H*rt**2/a**2,-(r*(A+At)/a)**2,-2*m2*r*r*f*f,2*(q*A*r*f)**2/H,2*r*r*H*ft**2/a**2]
        return np.abs(sum(T)).max(), np.abs(sum(T)/sum(abs(x) for x in T)).max()
    def info(s):
        r=s.u[0][-1];H=s.u[1][-1]/s.a**2;E=s.u[2][-1]/s.a
        return dict(x=s.q/s.De,phi0=s.u[3][0],u=s.q*s.u[2][0]/s.De,r=r,phimax=s.u[3].max(),con=s.check()[1],
            nu=s.nu,
            dE=E*r/np.sqrt(1+3*r*r)-1,dH=H*r*r/(1+6*r*r)-1)
    def DC(s):
        """log slope of rho^{1/2} phi, turned into D/C: phi=rho^-1/2 (C + D ln rho), rho=proper AdS2 coordinate with h=k^2 rho^2 and rho measured in units where ln rho=0 at h=1"""
        f=s.u[3][-1];sl=(s.D1@s.u[3])[-1]/f+.5; T=np.log(np.sqrt(s.u[1][-1])*np.exp(s.t[-1])); return sl/(1-sl*T)
    def interp(s,o):
        """evaluate this solution on grid of o"""
        from numpy.polynomial import chebyshev as Ch
        l=o.a*(np.exp(o.t)-1);t=np.log1p(l/s.a);out=np.zeros((4,o.N));n1=s.n+1
        # convert to physical
        for i in range(s.M):
            m=(t>=s.e[i]-1e-13)&(t<=s.e[i+1]+1e-13);y=(2*t[m]-s.e[i]-s.e[i+1])/(s.e[i+1]-s.e[i]);xg=cheb(s.n)[1]
            for k in range(4): out[k,m]=Ch.chebval(y,Ch.chebfit(xg,s.u[k][i*n1:(i+1)*n1],s.n))
        m=t>s.e[-1]
        if m.any():
            for k in range(3): out[k,m]=s.u[k][-1]
            D=-(s.D1@s.u[3])[-1]/s.u[3][-1]; out[3,m]=s.u[3][-1]*np.exp(-D*(t[m]-s.e[-1]))
        f=(1+l/o.a)/(1+l/s.a); out[1]/=f**2; out[2]/=f; return out
def from_shoot(o,tr,De,x):
    """tr rows: s,R,P,k,E,B,phi,psi. Cut at the point closest to the throat and extend analytically."""
    q=x*De;w=abs(tr[:,2])/tr[:,1]+tr[:,6]**2+tr[:,7]**2;j=max(np.argmin(w),5);T=tr[:j+1]
    from scipy.interpolate import CubicHermiteSpline as CH
    from scipy.integrate import cumulative_simpson
    S=np.linspace(T[0,0],T[-1,0],20001);R=CH(T[:,0],T[:,1],T[:,2])(S);k=np.interp(S,T[:,0],T[:,3]);B=CH(T[:,0],T[:,5],T[:,4]-T[:,3]*T[:,5])(S);ph=CH(T[:,0],T[:,6],T[:,7])(S)
    al=cumulative_simpson(k,x=S,initial=0);l=T[0,0]+cumulative_simpson(np.exp(al),x=S,initial=0)
    lo=o.a*(np.exp(o.t)-1);u=np.zeros((4,o.N));i=lo<=l[-1]
    u[0,i]=np.interp(lo[i],l,R);h=np.interp(lo[i],l,np.exp(2*al));u[1,i]=h;u[2,i]=np.interp(lo[i],l,B*np.exp(al));u[3,i]=np.interp(lo[i],l,ph)
    i=~i;r0=R[-1];kk=np.sqrt(1+6*r0**2)/r0;E=np.sqrt(1+3*r0**2)/r0;ha=np.exp(al[-1]);z=ha/kk+(lo[i]-l[-1])
    u[0,i]=r0;u[1,i]=(kk*z)**2;u[2,i]=B[-1]*ha+E*(lo[i]-l[-1]);m=De*(De-3);D=.5+np.sqrt(max(.01,.25+(m-q*q*E*E/kk**2)/kk**2));u[3,i]=ph[-1]*(z*kk/ha)**(-D)
    ww=1+lo/o.a;u[1]/=ww**2;u[2]/=ww;return u,q
