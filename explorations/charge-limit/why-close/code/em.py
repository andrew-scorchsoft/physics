# static axisymmetric Einstein-Maxwell, Poincare AdS4 T=0, DeTurck, pseudo-spectral. R_ab=-3g+2(F F-g F^2/4)
import numpy as np, sys
def cheb(n,a,b):
    k=np.arange(n);x=np.cos(np.pi*k/(n-1))[::-1];c=np.ones(n);c[0]=c[-1]=2;c*=(-1.)**k
    X=np.tile(x,(n,1)).T;dX=X-X.T;D=np.outer(c,1/c)/(dX+np.eye(n));D-=np.diag(D.sum(1))
    return a+(b-a)*(x+1)/2,D*2/(b-a)
class Grid:
    def __init__(g,ns,nt):
        g.s,Ds=cheb(ns,0,1);g.t,Dt=cheb(nt,0,np.pi/2);g.ns,g.nt=ns,nt
        g.S,g.T=[w.ravel() for w in np.meshgrid(g.s,g.t,indexing='ij')]
        I=np.eye;g.Ds=np.kron(Ds,I(nt));g.Dt=np.kron(I(ns),Dt)
        g.L=[np.eye(ns*nt),g.Ds,g.Dt,np.kron(Ds@Ds,I(nt)),np.kron(Ds,Dt),np.kron(I(ns),Dt@Dt)]
        e=1e-12;g.bs0=g.S<e;g.bs1=g.S>1-e;g.bt0=g.T<e;g.bt1=g.T>np.pi/2-e
        g.int=~(g.bs0|g.bs1|g.bt0|g.bt1)
def metric(S,T,U):
    """U: list of jets [f,fs,ft,fss,fst,ftt] for Q1,Q2,Q3,Q4,Q5,A -> g,dg,ddg (2 dims x of 4), arrays [pts,...]"""
    n=len(S);one=np.ones(n)
    # known prefactors and their jets, conformal factor 1/(rho^2 cos^2)
    c,si=np.cos(T),np.sin(T)
    ta=si/c;sec2=1/c**2
    # s-functions: gtt: (1-s)^2/s^2 ; gss: drho^2/rho^2=ds^2/(s^2(1-s)^2) ; gtheta:1 ; gphi: 1 ; gst: 1/(s(1-s))
    def sj(k): 
        if k==0: f=(1/S-1);fp=-1/S**2;fpp=2/S**3; return f*f,2*f*fp,2*fp*fp+2*f*fpp
        h=1/(S*(1-S));hp=-(1-2*S)*h*h;hpp=2*h*h-2*(1-2*S)*h*hp
        if k==1: return h*h,2*h*hp,2*hp*hp+2*h*hpp
        if k==2: return one,0*one,0*one
        if k==4: return h,hp,hpp
    e=(sec2,2*sec2*ta,2*sec2*(sec2+2*ta**2)) # sec^2 jets
    tt=(ta**2,2*ta*sec2,2*sec2**2+4*ta**2*sec2) # tan^2
    def prod(a,b,q,sg=1):
        # a(s) b(t) q
        f=[a[0]*b[0],a[1]*b[0],a[0]*b[1],a[2]*b[0],a[1]*b[1],a[0]*b[2]]
        return [sg*f[0]*q[0],sg*(f[1]*q[0]+f[0]*q[1]),sg*(f[2]*q[0]+f[0]*q[2]),sg*(f[3]*q[0]+2*f[1]*q[1]+f[0]*q[3]),
                sg*(f[4]*q[0]+f[1]*q[2]+f[2]*q[1]+f[0]*q[4]),sg*(f[5]*q[0]+2*f[2]*q[2]+f[0]*q[5])]
    comps={(0,0):prod(sj(0),e,U[0],-1),(1,1):prod(sj(1),e,U[1]),(2,2):prod(sj(2),e,U[2]),(3,3):prod(sj(2),tt,U[3]),(1,2):prod(sj(4),e,U[4])}
    dt=complex if any(np.iscomplexobj(w) for u in U for w in u) else float
    g=np.zeros((n,4,4),dt);dg=np.zeros((n,4,4,4),dt);ddg=np.zeros((n,4,4,4,4),dt)
    for (i,j),f in comps.items():
        for (p,q) in {(i,j),(j,i)}:
            g[:,p,q]=f[0];dg[:,1,p,q]=f[1];dg[:,2,p,q]=f[2];ddg[:,1,1,p,q]=f[3];ddg[:,1,2,p,q]=ddg[:,2,1,p,q]=f[4];ddg[:,2,2,p,q]=f[5]
    return g,dg,ddg
E=lambda s,*a:np.einsum(s,*a,optimize=True)
def chris(g,dg,ddg):
    gi=np.linalg.inv(g)
    L=.5*(dg.transpose(0,2,1,3)*1.0) # placeholder
    # Gamma_{c,ab} = 1/2(d_a g_cb + d_b g_ca - d_c g_ab)
    G1=.5*(E('nacb->ncab',dg)+E('nbca->ncab',dg)-dg)
    dG1=.5*(E('neacb->necab',ddg)+E('nebca->necab',ddg)-E('necab->necab',ddg))
    dgi=-E('ncp,nepq,nqd->necd',gi,dg,gi)
    G=E('ncd,ndab->ncab',gi,G1);dG=E('necd,ndab->necab',dgi,G1)+E('ncd,nedab->necab',gi,dG1)
    return gi,G,dG
def resid(S,T,U,ref):
    g,dg,ddg=metric(S,T,U);gi,G,dG=chris(g,dg,ddg);Gr,dGr=ref
    R=E('nccab->nab',dG)-E('nbcac->nab',dG)+E('nccd,ndab->nab',G,G)-E('ncbd,ndac->nab',G,G)
    X=G-Gr;xi=E('nab,ncab->nc',gi,X)
    dgi=-E('ncp,nepq,nqd->necd',gi,dg,gi)
    dxi=E('neab,ncab->nec',dgi,X)+E('nab,necab->nec',gi,dG-dGr)
    # nabla_a xi_b = g_bc(d_a xi^c + G^c_ad xi^d)
    N=E('nbc,nac->nab',g,dxi+E('ncad,nd->nac',G,xi))
    R=R-.5*(N+N.transpose(0,2,1))
    A=U[5];F=np.zeros((len(S),4),g.dtype);F[:,1]=A[1];F[:,2]=A[2] # F_{i t}=d_i A
    F2=np.zeros_like(g);gE=E('nij,ni,nj->n',gi,F,F);gtt=gi[:,0,0]
    # F_ac F_b^c: ij: F_i F_j g^tt ; tt: gE ; F^2=2 g^tt gE
    F2+=E('ni,nj,n->nij',F,F,gtt);F2[:,0,0]+=gE
    R=R+3*g-2*(F2-.5*g*(gtt*gE)[:,None,None])
    # Maxwell: nabla^i F_i^t : g^{ij}(d_i d_j A - Gam^k_ij d_k A) - over all ab for Gam -... = box A -  2 G^t_{ti} g^{ij} A_j... 
    dd=np.zeros_like(g);dd[:,1,1]=A[3];dd[:,1,2]=dd[:,2,1]=A[4];dd[:,2,2]=A[5]
    trG=E('nab,ncab->nc',gi,G) 
    M=E('nij,nij->n',gi,dd)-E('nc,nc->n',trG,F)-2*E('nt,ni,ni->n',gtt[:,None],0*F,F) 
    lnN=.5*E('n,nc->nc',gtt,dg[:,:,0,0]) # d ln N
    M=M-2*E('nij,ni,nj->n',gi,lnN,F)
    c2=np.cos(T)**2;h=S*(1-S);f=S/(1-S)
    return [R[:,0,0]*c2*f*f,R[:,1,1]*c2*h*h,R[:,2,2]*c2,R[:,3,3]*c2/np.sin(T)**2,R[:,1,2]*c2*h,M/c2]
def solve(gr,mu,u0,tol=1e-9,verb=0,maxit=15):
    n=len(gr.S);I=gr.int;S,T=gr.S[I],gr.T[I];one=np.ones(n)
    refU=[[(1. if (k<4 and j==0) else 0.)*np.ones(I.sum()) for j in range(6)] for k in range(6)]
    g,dg,ddg=metric(S,T,refU);_,Gr,dGr=chris(g,dg,ddg)
    rho=np.where(gr.bs1,1e300,gr.S/np.where(gr.bs1,1,1-gr.S));mub=mu(rho)
    u=u0.copy();eye=np.eye(n)
    for it in range(maxit):
        jets=[[(L@u[k])[I] for L in gr.L] for k in range(6)]
        r0=resid(S,T,jets,(Gr,dGr));Res=np.zeros((6,n));J=np.zeros((6*n,6*n))
        for e in range(6):Res[e,I]=r0[e]
        idx=np.where(I)[0]
        for k in range(6):
            for j in range(6):
                jj=[[w.astype(complex) if 0 else w for w in q] for q in jets];jj[k]=list(jj[k]);jj[k][j]=jj[k][j]+1e-30j
                d=resid(S,T,jj,(Gr,dGr))
                for e in range(6):
                    v=d[e].imag/1e-30
                    if np.any(v):J[np.ix_(e*n+idx,np.arange(k*n,(k+1)*n))]+=v[:,None]*gr.L[j][I]
        B=~I;tgt=np.zeros((6,n));tgt[:4]=1;tgt[5]=np.where(gr.bs1,0,mub)
        ax=gr.bt0&~gr.bs0&~gr.bs1;di=B&~ax
        for k in range(6):
            i=np.where(di)[0];Res[k,i]=u[k,i]-tgt[k,i];J[k*n+i,k*n+i]=1
            i=np.where(ax)[0]
            if k in(0,1,3,5):Res[k,i]=(gr.Dt@u[k])[i];J[np.ix_(k*n+i,np.arange(k*n,(k+1)*n))]=gr.Dt[i]
            if k==2:Res[k,i]=u[2,i]-u[3,i];J[2*n+i,2*n+i]=1;J[2*n+i,3*n+i]=-1
            if k==4:Res[k,i]=u[4,i];J[4*n+i,4*n+i]=1
        du=np.linalg.solve(J,-Res.ravel()).reshape(6,n);u+=du;er=abs(du).max()
        if verb:print('  it',it,'res %.2e du %.2e'%(abs(Res).max(),er),flush=True)
        if er<tol:return u,True
        if er>50 or not np.isfinite(er):return u,False
    return u,False
def start(gr):
    u=np.zeros((6,len(gr.S)));u[:4]=1;return u
def Pfield(gr,u):
    with np.errstate(all='ignore'):
        P=u[5]*gr.S/(1-gr.S)*np.cos(gr.T)/np.sqrt(u[0])
    P[gr.bs1]=0;return P
