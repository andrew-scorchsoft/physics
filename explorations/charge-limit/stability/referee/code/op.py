# referee's own linear operator: own tensors (complex step on the nonlinear equations), own grid (s=ln R, xi=z/R), hyperboloidal time tau=t-h(R)
import os; os.environ.setdefault('OMP_NUM_THREADS','1'); os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np, sys
from scipy.linalg import lapack
D_='./code/disc/'
sys.path.insert(0,D_)
es=np.einsum
# ---------- nonlinear equations from jets. index order g[a,b],dg[a,b,c]=d_c g_ab, dd[a,b,c,d]
def gamma(g,dg,dd):
    gi=np.moveaxis(np.linalg.inv(np.moveaxis(g,-1,0)),0,-1)
    L=.5*(es('dbcm->dbcm',dg)+es('dcbm->dbcm',dg)-es('bcdm->dbcm',dg))
    dL=.5*(dd+es('dcbem->dbcem',dd)-es('bcdem->dbcem',dd))
    dgi=-es('apm,pqem,qbm->abem',gi,dg,gi,optimize=True)
    return gi,es('adm,dbcm->abcm',gi,L),es('adem,dbcm->abcem',dgi,L)+es('adm,dbcem->abcem',gi,dL),dgi
SYM=[1]
AXFIX=[1]
ONLYV=[0]
CUT=[0.,.4,1.,0]
DAMP=[0.,0.]  # [gauge damping, constraint damping], rates in t
def EQ(J,ref,q,m2,gauge=1.):
    g,dg,dd,A,dA,ddA,r,dr,ddr,i,di,ddi=J; Gb,dGb=ref[:2]
    gi,G,dG,dgi=gamma(g,dg,dd)
    tr=es('aabm->bm',G)
    Ric=es('cabcm->abm',dG)-es('ccabm->abm',dG)+es('cm,cabm->abm',tr,G)-es('dcam,cdbm->abm',G,G)
    # DeTurck vector, index up, derivative
    C=G-Gb;X=es('bcm,abcm->am',gi,C);dX=es('bcem,abcm->aem',dgi,C)+es('bcm,abcem->aem',gi,dG-dGb)
    if len(ref)>2 and SYM[0]:
        g0,dg0,nt,dnt=ref[2:6];gi0,dgi0,dd0=ref[6:9];h=g-g0;dh=dg-dg0;gt=g0[0,0]
        al=.5*dg0[0,0]/gt;dal=.5*dd0[0,0]/gt-.5*es('am,bm->abm',dg0[0,0],dg0[0,0])/gt**2;al,dal=ref[9](al,dal) if len(ref)>9 else (al,dal)   # a_i=d_i ln N, d_e a_i
        au=es('abm,bm->am',gi0,al);dau=es('abem,bm->aem',dgi0,al)+es('abm,bem->aem',gi0,dal)
        v=-nt*al*h[0,0];dv=-(es('em,im->iem',dnt,al)*h[0,0]+nt*dal*h[0,0]+nt*es('im,em->iem',al,dh[0,0]))
        v=v.astype(h.dtype);dv=dv.astype(h.dtype);v[0]=-2*es('im,im->m',au,h[0]);dv[0]=-2*(es('iem,im->em',dau,h[0])+es('im,iem->em',au,dh[0]))
        ww,dww=ref[10] if len(ref)>10 else (1.,0*dnt);nt_,dnt_=nt,dnt;nt=nt*ww;dnt=dnt*ww+nt_*dww
        w=h[0]*np.array([.5,1,1,1])[:,None];dw=dh[0]*np.array([.5,1,1,1])[:,None,None]
        v=v-DAMP[0]*nt*w;dv=dv-DAMP[0]*(dnt[None]*w[:,None]+nt*dw);nt,dnt=nt_,dnt_
        if SYM[0]==2: # elliptic (Coulomb-like) gauge: the damping rate becomes -d/dt, so gauge and constraint sectors contain no rate at all
            wt=dh[0][:,0]*np.array([.5,1,1,1])[:,None];dwt=dd[0][:,0]*np.array([.5,1,1,1])[:,None,None]
            v=v+nt*wt;dv=dv+dnt[None]*wt[:,None]+nt*dwt
        X=X+es('abm,bm->am',gi,v);dX=dX+es('abem,bm->aem',dgi,v)+es('abm,bem->aem',gi,dv);Xl=es('abm,bm->am',g,X)
        P=np.zeros_like(E0:=es('am,bm->abm',Xl,Xl));P[0]+=Xl[0]*al;P[:,0]+=Xl[0]*al;P[0,0]=es('im,im->m',au,Xl)/nt+.5*DAMP[1]*ww*Xl[0]
        if SYM[0]==2:
            Xt=es('abm,bm->am',g,dX[:,0]);P[0,0]-=.5*Xt[0]
            for i_ in (1,2,3): P[0,i_]-=.5*Xt[i_];P[i_,0]-=.5*Xt[i_]
        for i_ in (1,2,3): P[0,i_]+=.5*DAMP[1]*ww*Xl[i_];P[i_,0]+=.5*DAMP[1]*ww*Xl[i_]
        cd=-(P-.5*g0*es('abm,abm->m',gi0,P))
    elif len(ref)>2 and (DAMP[0] or DAMP[1]):
        g0,dg0,nt,dnt=ref[2:6]   # nt=1/N^2 (contravariant t component of n/N), gradient
        h=g-g0;dh=dg-dg0; v=-DAMP[0]*nt*h[:,0]; dv=-DAMP[0]*(dnt[None]*h[:,0][:,None]+nt*dh[:,0])
        X=X+es('abm,bm->am',gi,v);dX=dX+es('abem,bm->aem',dgi,v)+es('abm,bem->aem',gi,dv)
        Xl=es('abm,bm->am',g,X);nl=g[:,0]*nt;cd=DAMP[1]*(.5*(nl[:,None]*Xl[None]+Xl[:,None]*nl[None])-.5*g*(nt*Xl[0]))
    else: cd=0.
    lie=es('cm,abcm->abm',X,dg)+es('cbm,cam->abm',g,dX)+es('acm,cbm->abm',g,dX)
    F=es('bam->abm',dA)-dA            # dA[b,a]=d_a A_b ; F_ab=d_aA_b-d_bA_a
    dF=es('bacm->abcm',ddA)-ddA       # d_c F_ab = d_c d_a A_b - d_c d_b A_a
    Fm=es('acm,cdm->adm',F,gi); FF=es('adm,bdm->abm',Fm,F); F2=es('abm,abm->m',gi,FF)
    Dr=dr+q*A*i;Di=di-q*A*r
    S=2*(FF-.25*g*F2)+4*(es('am,bm->abm',Dr,Dr)+es('am,bm->abm',Di,Di))+2*m2*(r*r+i*i)*g
    E=Ric+3*g-S-.5*gauge*lie+gauge*cd
    # Maxwell nabla^a F_ab = g^{ac}(d_c F_ab - G^e_ca F_eb - G^e_cb F_ae)
    Gc=es('acm,eacm->em',gi,G)
    mx=es('acm,abcm->bm',gi,dF)-es('em,ebm->bm',Gc,F)-es('acm,ecbm,aem->bm',gi,G,F,optimize=True)
    mx=mx-2*q*(i*Dr-r*Di)
    # Lorenz term with BACKGROUND connection contracted by g (only linear order in dA matters because of ref A subtraction below)
    return E,mx,Gc,gi,dgi,G,dG
def EQall(J,ref,q,m2,A0,gauge=1.):
    g,dg,dd,A,dA,ddA,r,dr,ddr,i,di,ddi=J
    E,mx,Gc,gi,dgi,G,dG=EQ(J,ref,q,m2,gauge)
    a,da,dda=A-A0[0],dA-A0[1],ddA-A0[2]   # gauge fix acts on A-A0
    Gb,dGb=ref[:2]; Gbc=es('bcm,abcm->am',gi,Gb); dGbc=es('bcem,abcm->aem',dgi,Gb)+es('bcm,abcem->aem',gi,dGb)
    dchi=es('abem,abm->em',dgi,da)+es('abm,abem->em',gi,dda)-es('aem,am->em',dGbc,a)-es('am,aem->em',Gbc,da)
    if len(ref)>2 and (DAMP[0] or DAMP[1]):
        g0,dg0,nt,dnt=ref[2:6];ww,dww=ref[10] if len(ref)>10 else (1.,0*dnt);dnt=dnt*ww+nt*dww;nt=nt*ww;chi=es('abm,abm->m',gi,da)-es('am,am->m',Gbc,a)-DAMP[0]*nt*a[0]
        dchi=dchi-DAMP[0]*(dnt*a[0]+nt*da[0])-DAMP[1]*g[:,0]*nt*chi
    if len(ref)>2 and SYM[0]==2:
        nt,dnt=ref[4:6];dchi=dchi+dnt*da[0,0]+nt*dda[0,0];dchi=dchi+g[:,0]*nt*dchi[0]
    mx=mx+gauge*dchi
    Au=es('abm,bm->am',gi,A);A2=(Au*A).sum(0);divA=es('abm,abm->m',gi,dA)-(Gc*A).sum(0)
    bx=lambda d1,d2:es('abm,abm->m',gi,d2)-(Gc*d1).sum(0)
    kr=bx(dr,ddr)+2*q*(Au*di).sum(0)+q*divA*i-(q*q*A2+m2)*r
    ki=bx(di,ddi)-2*q*(Au*dr).sum(0)-q*divA*r-(q*q*A2+m2)*i
    return E,mx,kr,ki
# ---------- 2-variable jets (f,s,th,ss,sth,thth)
def jm(a,b): return np.array([a[0]*b[0],a[1]*b[0]+a[0]*b[1],a[2]*b[0]+a[0]*b[2],a[3]*b[0]+2*a[1]*b[1]+a[0]*b[3],a[4]*b[0]+a[1]*b[2]+a[2]*b[1]+a[0]*b[4],a[5]*b[0]+2*a[2]*b[2]+a[0]*b[5]])
def jf(a,f0,f1,f2): return np.array([f0,f1*a[1],f1*a[2],f1*a[3]+f2*a[1]**2,f1*a[4]+f2*a[1]*a[2],f1*a[5]+f2*a[2]**2])
def jp(a,p): return jf(a,a[0]**p,p*a[0]**(p-1.),p*(p-1.)*a[0]**(p-2.))
def je(a): e=np.exp(a[0]); return jf(a,e,e,e)
def cheb_radau(N):
    x=-np.cos(2*np.pi*np.arange(N)/(2*N-1)); X=x[:,None]-x[None]+np.eye(N); w=1/np.prod(X,1)
    D=(w[None]/w[:,None])/X; np.fill_diagonal(D,0); np.fill_diagonal(D,-D.sum(1)); return (1+x)/2,2*D,x
def fornberg(x0,x,m):
    n=len(x);c=np.zeros((m+1,n));V=np.vander(x-x0,n,increasing=True).T
    sc=np.abs(x-x0).max();V=np.vander((x-x0)/sc,n,increasing=True).T
    for k in range(m+1):
        b=np.zeros(n);b[k]=[1,1,2][k]/sc**k;c[k]=np.linalg.solve(V,b)
    return c
class Bg:
    """background from the stored disc solution, moved to my grid (exact chain rule, their interpolation)"""
    def __init__(o,f):
        import disc; z=np.load(f); o.P=disc.Disc(**eval(str(z['par'][0]),{'np':np})); o.u=z['u'];o.a=float(z['a']);o.q=np.sqrt(float(z['q2']));o.De=o.P.Dl;o.z0=o.P.z0
        if AXFIX[0]:
            from numpy.polynomial import legendre as lg
            P=o.P;d=o.u[...,4]-o.u[...,3];V=lg.legvander(P.y,P.nc-1);co=np.linalg.solve(V,d.T);ep=co.sum(0);em=((-1.)**np.arange(P.nc))@co
            cor=ep[:,None]*(1+P.c)/2+em[:,None]*(1-P.c)/2;o.axerr=np.abs(cor[:-1]).max();o.u=o.u.copy();o.u[...,4]-=cor
        o.J=o.P.jets(o.u) # (nR,nc,7,6) X,Y jets
    def on(o,s,th):
        P=o.P;zt=np.exp(s+1j*th);z0=o.z0;W=(zt-z0)/(zt+z0); X,Y=W.real,W.imag
        Yg=(P.Y).reshape(P.nR,P.nc); J=o.J.copy(); J[...,2]/=Yg[...,None]; J[...,4]/=Yg[...,None]
        R=np.abs(W);c=np.clip(X/R,-1,1); out=np.empty((6,7,len(s)))
        for k in range(6): out[k]=P.interp(J[...,k],R,c).T
        out[2]*=Y;out[4]*=Y
        # W derivatives with respect to ln zeta
        W1=2*z0*zt/(zt+z0)**2; W2=W1*(1-2*zt/(zt+z0)); 
        g=zt/(zt+z0); dg=g*(1-g); W3=W2*(1-2*g)-2*W1*dg; W4=W3*(1-2*g)-4*W2*dg-2*W1*dg*(1-2*g)
        jt=lambda a,b,c:np.array([a,b,1j*b,c,1j*c,-c])
        jW=jt(W,W1,W2);jW1=jt(W1,W2,W3)
        x,y=jW.real,jW.imag; v1=jW1  # dW=W1(ds+i dth): X_s=Re W1, Y_s=Im W1, X_th=-Im W1, Y_th=Re W1
        def comp(q): # chain rule for function with XY jets q
            f=np.empty_like(q);f[0]=q[0];f[1]=q[1]*x[1]+q[2]*y[1];f[2]=q[1]*x[2]+q[2]*y[2]
            for k,(a,b) in ((3,(1,1)),(4,(1,2)),(5,(2,2))): f[k]=q[3]*x[a]*x[b]+q[4]*(x[a]*y[b]+x[b]*y[a])+q[5]*y[a]*y[b]+q[1]*x[k]+q[2]*y[k]
            return f
        u=[comp(out[:,k]) for k in range(7)]
        one=np.zeros_like(x);one[0]=1
        D=one-jm(x,x)-jm(y,y); omx=one-x; S=jm(omx,omx)+jm(y,y); c4=4*jp(D,-2); itz=jm(jp(S,2),jp(D,-2))/z0**2
        a,b=v1.real,v1.imag
        gxx=jm(c4,je(u[1]));gxy=jm(c4,jm(y,u[2]));gyy=jm(c4,je(u[3]))
        gss=jm(gxx,jm(a,a))+2*jm(gxy,jm(a,b))+jm(gyy,jm(b,b))
        gtt_=jm(gxx,jm(b,b))-2*jm(gxy,jm(a,b))+jm(gyy,jm(a,a))
        gst=-jm(gxx,jm(a,b))+jm(gxy,jm(a,a)-jm(b,b))+jm(gyy,jm(a,b))
        M=len(s);g=np.zeros((4,4,M));dg_=np.zeros((4,4,4,M));dd=np.zeros((4,4,4,4,M))
        def put(j,i,k):
            for p,q_ in {(i,k),(k,i)}:
                g[p,q_]=j[0];dg_[p,q_,1]=j[1];dg_[p,q_,2]=j[2];dd[p,q_,1,1]=j[3];dd[p,q_,1,2]=dd[p,q_,2,1]=j[4];dd[p,q_,2,2]=j[5]
        put(-jm(itz,je(u[0])),0,0);put(gss,1,1);put(gst,1,2);put(gtt_,2,2);put(jm(c4,jm(jm(y,y),je(u[4]))),3,3)
        A=np.zeros((4,M));dA=np.zeros((4,4,M));ddA=np.zeros((4,4,4,M))
        def sj(j): 
            d1=np.zeros((4,M));d2=np.zeros((4,4,M));d1[1],d1[2]=j[1],j[2];d2[1,1],d2[2,2]=j[3],j[5];d2[1,2]=d2[2,1]=j[4];return j[0],d1,d2
        A[0],dA[0],ddA[0]=sj(jm(jp(S,.5),u[5]))
        r,dr,ddr=sj(jm(jm(jp(D,o.De),jp(S,-.5)),u[6])); Z=np.zeros
        return [g,dg_,dd,A,dA,ddA,r,dr,ddr,Z(M),Z((4,M)),Z((4,4,M))]
FLD=[('tt',),('ts',),('ss',),('t+',),('t-',),('s+',),('s-',),('++',),('+-',),('--',),('At',),('As',),('A+',),('A-',),('pr',),('pi',)]
def powr(n,m):
    k={'+':-1,'-':1}; h=sum(k.get(c,0) for c in n) if n not in('At','As','pr','pi') else 0
    return abs(m+h)
class Op:
    def __init__(o,bg,Ns=70,Nx=22,m=0,smin=-4.,smax=5.,eps=.25,Lh=3.,hyper=True,gauge=1.,p=3,s0=None,verb=True,out=0.,wR=0.,kap=0.):
        o.m,o.bg,o.Ns,o.Nx=m,bg,Ns,Nx; s0=np.log(bg.z0) if s0 is None else s0; o.p=p
        t=np.linspace(np.arcsinh((smin-s0)/eps),np.arcsinh((smax-s0)/eps),Ns+1); o.sf=s0+eps*np.sinh(t); o.s=o.sf[1:]
        xi,Dx,_=cheb_radau(Nx+1)
        if kap: # 1-xi=sinh(kap(1-x))/sinh(kap)
            dx_=kap*np.cosh(kap*(1-xi))/np.sinh(kap); o.om=np.sinh(kap*(1-xi))/np.sinh(kap); xi=1-o.om; Dx=Dx/dx_[:,None]
        else: o.om=1-xi
        o.xi=xi[1:]; o.Dx=Dx[1:,1:]; o.Dxx=(Dx@Dx)[1:,1:]; o.xif=xi
        S=np.repeat(o.s,Nx);XI=np.tile(o.xi,Ns);OM=np.tile(o.om[1:],Ns);rho=np.sqrt(OM*(1+XI));th=2*np.arcsin(np.sqrt(OM/2));R=np.exp(S);M=len(S);o.S,o.XI,o.R,o.rho=S,XI,R,rho
        B=bg.on(S,th);o.B=B;q,m2=bg.q,bg.De*(bg.De-3);A0=(B[3],B[4],B[5]);gi_,G,dG,dgi_=gamma(*B[:3]);nt=-1/B[0][0,0];ref=(G,dG,B[0],B[1],nt,B[1][0,0]*nt**2,gi_,dgi_,B[2])
        if CUT[0]:
            s1,wd=np.log(CUT[0]),CUT[1];tt_=np.tanh((S-s1)/wd);w_=.5*(1-tt_);dw_=-.5*(1-tt_**2)/wd;tn=np.sin(th)/np.cos(th)
            aA=np.zeros((4,M));aA[1]=-1;aA[2]=tn;dA_=np.zeros((4,4,M));dA_[2,2]=1+tn**2
            def cutf(al,dal):
                wa=0*w_ if CUT[3] else w_;x=al-(1-wa)*aA;dx=dal-(1-wa)*dA_;dx=dx.copy();dx[1]+=(0 if CUT[3] else 1)*dw_*aA;dx[:]=dx;return CUT[2]*x,CUT[2]*dx
            ref=ref+(cutf,(w_,np.array([0*S,dw_,0*S,0*S])))
        rs=EQall(B,ref,q,m2,A0); fr=np.array([np.sqrt(np.abs(B[0][k,k])) for k in range(4)]); o.onshell=np.abs(rs[0]/fr[:,None]/fr[None]).max((0,1)),np.abs(rs[1]/fr).max(0),np.abs(rs[2])
        o.xi2=None
        if verb: print('on-shell residual (orthonormal) max: Einstein %.1e Maxwell %.1e scalar %.1e'%tuple(x.max() for x in o.onshell),flush=True)
        # height function
        if hyper: h1=R*R/np.sqrt(R*R+Lh**2);h2=R*R*(R*R+2*Lh**2)/(R*R+Lh**2)**1.5   # dh/ds, d2h/ds2
        else: h1=0*R;h2=0*R
        # basis one-forms as (component index -> function of (s,theta) jets)
        c=np.cos(th);si=rho;Z=np.zeros(M);one=np.zeros((6,M));one[0]=1
        Rj=np.array([R,R,Z,R,Z,Z]);sj=np.array([si,Z,c,Z,Z,-si]);cj=np.array([c,Z,-si,Z,Z,-c]);iz=jm(jp(Rj,-1),jp(cj,-1))  # 1/z
        f1={'t':{0:one+0j},'s':{1:Rj+0j},'+':{2:Rj+0j,3:1j*jm(Rj,sj)},'-':{2:Rj+0j,3:-1j*jm(Rj,sj)}}
        V={'t':{0:1+0j*Z},'s':{1:1/R+0j},'+':{2:.5/R+0j,3:-.5j/(R*si)},'-':{2:.5/R+0j,3:.5j/(R*si)}}
        names=[f[0] for f in FLD]; o.names=names; nf=16;o.nf=nf
        po=lambda k:one if k==0 else jp(sj,float(k))
        MON=10; K=np.zeros((MON,nf,nf,M),complex)
        im=1j*m
        def ujets(k):
            u=Z.copy();u1=np.zeros((4,M),complex);u2=np.zeros((4,4,M),complex); I=1+Z
            e=[Z]*10;e=[I if j==k else Z for j in range(10)];v,vT,vs,vx,vss,vsx,vxx,vTs,vTx,vTT=e
            u=v;u1[0]=vT;u1[1]=vs-h1*vT;u1[2]=-si*vx;u1[3]=im*v
            u2[0,0]=vTT;u2[0,1]=vTs-h1*vTT;u2[0,2]=-si*vTx;u2[0,3]=im*vT
            u2[1,1]=vss-2*h1*vTs+h1*h1*vTT-h2*vT;u2[1,2]=-si*(vsx-h1*vTx);u2[1,3]=im*(vs-h1*vT);u2[2,2]=si*si*vxx-c*vx;u2[2,3]=-im*si*vx;u2[3,3]=-m*m*v
            for a in range(4):
                for b in range(a): u2[a,b]=u2[b,a]
            return u,u1,u2
        def prod(pj,U): # pj jets in (s,th)
            u,u1,u2=U;d1=np.zeros((4,M),complex);d1[1],d1[2]=pj[1],pj[2];d2=np.zeros((4,4,M),complex);d2[1,1]=pj[3];d2[1,2]=d2[2,1]=pj[4];d2[2,2]=pj[5]
            return pj[0]*u, d1*u+pj[0]*u1, d2*u+pj[0]*u2+d1[:,None]*u1[None]+u1[:,None]*d1[None]
        e=1e-30
        def lin(comp,U):
            """comp: {component: jet}; returns equations"""
            tot=0
            P=[(k,prod(j,U)) for k,j in comp.items()]
            for part,ph in ((np.real,1.),(np.imag,1j)):
                J=[x.astype(complex) for x in B];any_=False
                for k,(v,d1,d2) in P:
                    v,d1,d2=part(v),part(d1),part(d2)
                    if not(np.any(v)or np.any(d1)or np.any(d2)): continue
                    any_=True
                    if isinstance(k,tuple):
                        for a,b in {k,k[::-1]}: J[0][a,b]+=1j*e*v;J[1][a,b]+=1j*e*d1;J[2][a,b]+=1j*e*d2
                    elif k in(0,1,2,3): J[3][k]+=1j*e*v;J[4][k]+=1j*e*d1;J[5][k]+=1j*e*d2
                    elif k=='r': J[6]=J[6]+1j*e*v;J[7]=J[7]+1j*e*d1;J[8]=J[8]+1j*e*d2
                    else: J[9]=J[9]+1j*e*v;J[10]=J[10]+1j*e*d1;J[11]=J[11]+1j*e*d2
                if any_: 
                    r=EQall(J,ref,q,m2,A0,gauge); tot=tot+ph*np.concatenate([(r[0].imag/e).reshape(16,-1),r[1].imag/e,r[2].imag[None]/e,r[3].imag[None]/e])
            return tot
        o.comps={};o.prod,o.ujets,o.ref,o.Rj,o.V=prod,ujets,ref,Rj,V;o.sc_R=R*c
        if ONLYV[0]: return
        for jf_,n in enumerate(names):
            w=po(powr(n,m));comp={}
            if n in('pr','pi'): comp={'r' if n=='pr' else 'i':jm(jp(cj,bg.De-1.),w)}
            elif n[0]=='A': comp={k:jm(v,w+0j) for k,v in f1[n[1]].items()}
            else:
                for a,x in f1[n[0]].items():
                    for b,y in f1[n[1]].items():
                        k=(min(a,b),max(a,b));t_=jm(jm(jm(x,y),w+0j),jm(iz,iz))*(1. if a==b else .5);comp[k]=comp.get(k,0)+t_
            if wR: comp={k:jm(v,jp(one+jm(Rj,Rj)/9.,wR)+0j) for k,v in comp.items()}
            o.comps[n]=comp
            for k in range(MON):
                r=lin(comp,ujets(k))
                if np.isscalar(r): continue
                Eab=r[:16].reshape(4,4,M);mxb=r[16:20]
                for ie,ne in enumerate(names):
                    if ne=='pr': K[k,ie,jf_]=r[20]*R*R
                    elif ne=='pi': K[k,ie,jf_]=r[21]*R*R
                    elif ne[0]=='A': K[k,ie,jf_]=sum(v*mxb[a] for a,v in V[ne[1]].items())*R*R
                    else: K[k,ie,jf_]=sum(v*x*Eab[a,b] for a,v in V[ne[0]].items() for b,x in V[ne[1]].items())*(R*R)*(R*c)**2
        o.imag=np.abs(K.imag).max()/np.abs(K).max();K=K.real
        # row scaling: principal second derivatives in space, plus time ones
        sc=1/np.maximum(np.abs(K[4:]).max((0,2)),1e-300);K=K*sc[None,:,None];o.K=K;o.scr=sc
        if verb: print('imaginary part of coefficients %.1e'%o.imag,flush=True)
        o.active=list(range(16)) if m else None
        if m==0: # polar sector: combine + and - : keep symmetric combos
            o.reduce0()
        o.nf=o.K.shape[1]
        if out is not None: # Sommerfeld at the last row
            L=slice((Ns-1)*Nx,Ns*Nx); o.K[:,:,:,L]=0
            I_=np.eye(o.nf)[:,:,None]; o.K[1][:,:,L]=I_*(R-h1)[L]; o.K[2][:,:,L]=I_*np.ones(Nx); o.K[0][:,:,L]=out*I_*np.ones(Nx)
        o.stencil()
    def stencil(o):
        Ns,p=o.Ns,o.p
        # s stencils, full grid sf (index 0 = Dirichlet), unknown rows 1..Ns
        o.w1=np.zeros((Ns,Ns+1));o.w2=np.zeros((Ns,Ns+1))
        for i in range(1,Ns+1):
            lo=max(0,min(i-p,Ns+1-(2*p+1)));hi=min(Ns+1,lo+2*p+1)
            lo=max(lo,i-p) if i+p>Ns else lo
            if i<p: lo,hi=0,min(Ns+1,i+p+1)
            idx=np.arange(lo,hi);w=fornberg(o.sf[i],o.sf[idx],2);o.w1[i-1,idx]=w[1];o.w2[i-1,idx]=w[2]
        o.w1=o.w1[:,1:];o.w2=o.w2[:,1:]
    def reduce0(o):
        n=o.names;ix=n.index;T=[];nm=[]
        for a in ('tt','ts','ss','+-','At','As','pr','pi'): v=np.zeros(16);v[ix(a)]=1;T.append(v);nm.append(a)
        for a,b in (('t+','t-'),('s+','s-'),('++','--'),('A+','A-')): v=np.zeros(16);v[ix(a)]=v[ix(b)]=1;T.append(v);nm.append(a)
        T=np.array(T).T; L=T/ (T**2).sum(0); 
        # check decoupling from the antisymmetric (axial) sector
        O=[]
        for a,b in (('t+','t-'),('s+','s-'),('++','--'),('A+','A-')): v=np.zeros(16);v[ix(a)]=1;v[ix(b)]=-1;O.append(v)
        O=np.array(O).T; x=np.abs(es('ei,kefm,fj->kijm',O,o.K,T)).max()/np.abs(o.K).max(); o.decouple=x
        o.K=es('ei,kefm,fj->kijm',L,o.K,T);o.names0=o.names;o.names=nm
    def blocks(o,c):
        """c: dict monomial->scalar weight applied; returns apply/band pieces. combos: spatial op = sum over monomials"""
        pass
    def band(o,wt):
        """banded storage for sum_k wt[k] K_k with k grouping: monomials 0..9 -> spatial derivative type"""
        typ=['1','1','s','x','ss','sx','xx','s','x','1'];nf,Nx,Ns=o.nf,o.Nx,o.Ns;nb=nf*Nx;n=Ns*nb;kl=ku=o.p*nb+nb-1
        A=np.zeros((2*kl+ku+1,n),order='F') if not any(isinstance(x,complex) for x in wt) else np.zeros((2*kl+ku+1,n),complex,order='F')
        K=o.K.reshape(10,nf,nf,Ns,Nx)
        C={}
        for k in range(10):
            if wt[k]!=0: C[typ[k]]=C.get(typ[k],0)+wt[k]*K[k]
        z=np.zeros((nf,nf,Ns,Nx));C={t:C.get(t,z) for t in('1','s','x','ss','sx','xx')};I=np.eye(Nx)
        for i in range(Ns):
            f=lambda T,D:es('efx,xy->xeyf',C[T][:,:,i],D)
            b0=f('1',I)+f('x',o.Dx)+f('xx',o.Dxx);b1=f('s',I)+f('sx',o.Dx);b2=f('ss',I)
            for j in range(max(0,i-o.p),min(Ns,i+o.p+1)):
                w1,w2=o.w1[i,j],o.w2[i,j]
                if w1==0 and w2==0 and i!=j: continue
                b=(w1*b1+w2*b2+(b0 if i==j else 0)).reshape(nb,nb)
                r0,c0=i*nb,j*nb
                # diagonal storage
                rr=np.arange(nb)
                for cc in range(nb): A[kl+ku+r0-(c0+cc):kl+ku+r0-(c0+cc)+nb,c0+cc]=b[:,cc]
        return A,kl,ku
    def mats(o):
        import scipy.sparse as sp
        out=[]
        for g in ([1,0,1,1,1,1,1,0,0,0],[0,1,0,0,0,0,0,1,1,0],[0]*9+[1]):
            typ=['1','1','s','x','ss','sx','xx','s','x','1'];nf,Nx,Ns=o.nf,o.Nx,o.Ns
            K=o.K.reshape(10,nf,nf,Ns,Nx);W1=sp.csr_matrix(o.w1);W2=sp.csr_matrix(o.w2);Is=sp.eye(Ns,format='csr');I=sp.eye(Nx,format='csr');Dx=sp.csr_matrix(o.Dx);Dxx=sp.csr_matrix(o.Dxx)
            G={'1':sp.kron(Is,I),'s':sp.kron(W1,I),'x':sp.kron(Is,Dx),'ss':sp.kron(W2,I),'sx':sp.kron(W1,Dx),'xx':sp.kron(Is,Dxx)}
            rows=[]
            tot=None
            for e in range(nf):
                for f in range(nf):
                    m=None
                    for k in range(10):
                        if g[k] and np.any(K[k,e,f]): t=sp.diags(K[k,e,f].ravel())@G[typ[k]];m=t if m is None else m+t
                    if m is None: continue
                    m=m.tocoo();p=lambda ix,ff:(ix//Nx)*(nf*Nx)+(ix%Nx)*nf+ff
                    rows.append((p(m.row,e),p(m.col,f),m.data))
            n=Ns*Nx*nf
            out.append(sp.csr_matrix((np.concatenate([r[2] for r in rows]),(np.concatenate([r[0] for r in rows]),np.concatenate([r[1] for r in rows]))),shape=(n,n)))
        return out  # M0,M1,M2

class Op2(Op):
    """same equations and time slices, coordinates of the hyperbolic disc centred on the star: polar (Rd,c)"""
    def __init__(o,bg,Nr=50,Nc=24,m=0,eps=.15,Lh=3.,hyper=True,gauge=1.,p=3,verb=True,wR=1.5,mk=2.,only=None):
        o.m,o.bg,o.Ns,o.Nx,o.p=m,bg,Nr,Nc,p;P=bg.P;z0=bg.z0
        T=np.arcsinh(1/eps);h=T/(Nr+.5);tt=(np.arange(Nr+1)+.5)*h;ff=lambda t:(lambda u:1.4*u-.4*u**3)(eps*np.sinh(t));Rg=ff(tt);Rg[-1]=1.;o.Rg=Rg;o.s=Rg[:-1]
        y,wt=np.polynomial.legendre.leggauss(Nc);c1=np.tanh(mk*y)/np.tanh(mk);gp=mk/np.cosh(mk*y)**2/np.tanh(mk)
        lw=np.array([-np.log(np.abs(y[i]-np.delete(y,i))).sum() for i in range(Nc)]);sg=np.array([np.prod(np.sign(y[i]-np.delete(y,i))) for i in range(Nc)]);bw=sg*np.exp(lw-lw.max())
        D=(bw[None]/bw[:,None])/(y[:,None]-y[None]+np.eye(Nc));np.fill_diagonal(D,0);np.fill_diagonal(D,-D.sum(1));D=D/gp[:,None];o.Dx=D;o.Dxx=D@D;o.xi=c1
        Rr=np.repeat(o.s,Nc);C=np.tile(c1,Nr);sn=np.sqrt(1-C*C);X,Y=Rr*C,Rr*sn;M=len(X);o.X,o.Y=X,Y;Z=np.zeros(M);I=1+Z;o.rho=Y
        J=bg.J.copy();Yg=P.Y.reshape(P.nR,P.nc);J[...,2]/=Yg[...,None];J[...,4]/=Yg[...,None];q_=np.empty((6,7,M))
        for k in range(6): q_[k]=P.interp(J[...,k],Rr,C).T
        q_[2]*=Y;q_[4]*=Y
        x=np.array([X,I,Z,Z,Z,Z]);y_=np.array([Y,Z,I,Z,Z,Z]);one=np.array([I,Z,Z,Z,Z,Z]);DD=one-jm(x,x)-jm(y_,y_);S=jm(one-x,one-x)+jm(y_,y_);c4=4*jp(DD,-2);itz=jm(jp(S,2),jp(DD,-2))/z0**2
        u=[q_[:,k] for k in range(7)]
        g=np.zeros((4,4,M));dg_=np.zeros((4,4,4,M));dd=np.zeros((4,4,4,4,M))
        def put(j,i,k):
            for a,b in {(i,k),(k,i)}:
                g[a,b]=j[0];dg_[a,b,1]=j[1];dg_[a,b,2]=j[2];dd[a,b,1,1]=j[3];dd[a,b,1,2]=dd[a,b,2,1]=j[4];dd[a,b,2,2]=j[5]
        put(-jm(itz,je(u[0])),0,0);put(jm(c4,je(u[1])),1,1);put(jm(c4,jm(y_,u[2])),1,2);put(jm(c4,je(u[3])),2,2);put(jm(c4,jm(jm(y_,y_),je(u[4]))),3,3)
        def sj(j):
            d1=np.zeros((4,M));d2=np.zeros((4,4,M));d1[1],d1[2]=j[1],j[2];d2[1,1],d2[2,2]=j[3],j[5];d2[1,2]=d2[2,1]=j[4];return j[0],d1,d2
        A=np.zeros((4,M));dA=np.zeros((4,4,M));ddA=np.zeros((4,4,4,M));A[0],dA[0],ddA[0]=sj(jm(jp(S,.5),u[5]))
        r,dr,ddr=sj(jm(jm(jp(DD,bg.De),jp(S,-.5)),u[6]));B=[g,dg_,dd,A,dA,ddA,r,dr,ddr,Z,np.zeros((4,M)),np.zeros((4,4,M))];o.B=B;o.phi=r
        q,m2=bg.q,bg.De*(bg.De-3);A0=(A,dA,ddA);gi_,G,dG,dgi_=gamma(g,dg_,dd);nt=-1/g[0,0];ref=(G,dG,g,dg_,nt,dg_[0,0]*nt**2,gi_,dgi_,dd);o.ref=ref
        rs=EQall(B,ref,q,m2,A0);fr=np.array([np.sqrt(np.abs(g[k,k])) for k in range(4)]);os_=np.abs(rs[0]/fr[:,None]/fr[None]).max((0,1));o.onshell=os_
        if verb: print('on-shell residual max: Einstein %.1e (median %.1e) Maxwell %.1e scalar %.1e'%(os_.max(),np.median(os_),np.abs(rs[1]/fr).max(),np.abs(rs[2]).max()),flush=True)
        W=X+1j*Y;pp=2/(1-W*W);p1=4*W/(1-W*W)**2;zt=z0*(1+W)/(1-W);sJ=np.array([np.log(np.abs(zt)),pp.real,-pp.imag,p1.real,-p1.imag,-p1.real]);Rb=np.abs(zt);o.Rb=Rb
        if hyper: h1=Rb*Rb/np.sqrt(Rb**2+Lh**2);h2=Rb**2*(Rb**2+2*Lh**2)/(Rb**2+Lh**2)**1.5;hJ=jf(sJ,0*Rb,h1,h2)
        else: hJ=np.zeros((6,M))
        RJ=np.array([Rr,C,sn,sn*sn/Rr,-C*sn/Rr,C*C/Rr]);CJ=np.array([C,sn*sn/Rr,-C*sn/Rr,-3*C*sn*sn/Rr**2,sn*(2*C*C-sn*sn)/Rr**2,C*(3*sn*sn-1)/Rr**2])
        wj=jp(one+jp(je(2*sJ),1.)/9.,wR) if wR else one
        wh=jp(one+je(2*sJ)/9.,wR/2) if wR else one
        Et={0:S/(2*z0)+0j};f1={'t':Et,'s':{1:one+0j},'+':{2:one+0j,3:1j*y_},'-':{2:one+0j,3:-1j*y_}}
        V={'t':{0:2*z0/S[0]+0j},'s':{1:I+0j},'+':{2:.5*I+0j,3:-.5j/Y},'-':{2:.5*I+0j,3:.5j/Y}}
        names=[f[0] for f in FLD];o.names=names;po=lambda k:one if k==0 else jp(y_,float(k));K=np.zeros((10,16,16,M),complex);im=1j*m;ix={1:1,2:2};s2={(1,1):3,(1,2):4,(2,2):5}
        def ujets(k):
            v,vT,vR,vc,vRR,vRc,vcc,vTR,vTc,vTT=[I if j==k else Z for j in range(10)];u1=np.zeros((4,M),complex);u2=np.zeros((4,4,M),complex)
            u1[0]=vT;u1[3]=im*v;u2[0,0]=vTT;u2[0,3]=im*vT;u2[3,3]=-m*m*v
            for a in (1,2):
                ra,ca,ha=RJ[a],CJ[a],hJ[a];u1[a]=ra*vR+ca*vc-ha*vT;u2[0,a]=ra*vTR+ca*vTc-ha*vTT;u2[a,3]=im*u1[a]
                for b in range(a,3):
                    k2=s2[a,b];rb,cb,hb=RJ[b],CJ[b],hJ[b]
                    u2[a,b]=RJ[k2]*vR+CJ[k2]*vc-hJ[k2]*vT+ra*rb*vRR+(ra*cb+rb*ca)*vRc+ca*cb*vcc-(ha*rb+hb*ra)*vTR-(ha*cb+hb*ca)*vTc+ha*hb*vTT
            for a in range(4):
                for b in range(a): u2[a,b]=u2[b,a]
            return v,u1,u2
        def prod(pj,U):
            u,u1,u2=U;d1=np.zeros((4,M),complex);d1[1],d1[2]=pj[1],pj[2];d2=np.zeros((4,4,M),complex);d2[1,1]=pj[3];d2[1,2]=d2[2,1]=pj[4];d2[2,2]=pj[5]
            return pj[0]*u,d1*u+pj[0]*u1,d2*u+pj[0]*u2+d1[:,None]*u1[None]+u1[:,None]*d1[None]
        e=1e-30
        def lin(PP):
            tot=0
            for part,ph in ((np.real,1.),(np.imag,1j)):
                Jt=[v.astype(complex) for v in B];any_=False
                for k,t3 in PP:
                    v,d1,d2=[part(np.asarray(t)) for t in t3]
                    if not(np.any(v)or np.any(d1)or np.any(d2)): continue
                    any_=True
                    if isinstance(k,tuple):
                        for a,b in {k,k[::-1]}: Jt[0][a,b]+=1j*e*v;Jt[1][a,b]+=1j*e*d1;Jt[2][a,b]+=1j*e*d2
                    else:
                        w={'r':6,'i':9}.get(k,3)
                        if w==3: Jt[3][k]+=1j*e*v;Jt[4][k]+=1j*e*d1;Jt[5][k]+=1j*e*d2
                        else: Jt[w]=Jt[w]+1j*e*v;Jt[w+1]=Jt[w+1]+1j*e*d1;Jt[w+2]=Jt[w+2]+1j*e*d2
                if any_: r=EQall(Jt,ref,q,m2,A0,gauge);tot=tot+ph*np.concatenate([(r[0].imag/e).reshape(16,-1),r[1].imag/e,r[2].imag[None]/e,r[3].imag[None]/e])
            return tot
        o.lin,o.prod,o.ujets=lin,prod,ujets;o.comps={};UJ=[ujets(k) for k in range(10)];o.UJ=UJ
        for jf_,n in enumerate(names):
            w=po(powr(n,m))
            if n in('pr','pi'): comp={'r' if n=='pr' else 'i':jm(jp(DD,bg.De-1.),jm(w,wh))}
            elif n[0]=='A': comp={k:jm(v,jm(w,wh)+0j) for k,v in f1[n[1]].items()}
            else:
                comp={}
                for a,x_ in f1[n[0]].items():
                    for b,yy in f1[n[1]].items():
                        k=(min(a,b),max(a,b));t_=jm(jm(jm(x_,yy),jm(w,wj)+0j),c4+0j)*(1. if a==b else .5);comp[k]=comp.get(k,0)+t_
            o.comps[n]=comp
            for k in range(10):
                r_=lin([(kk,prod(j,UJ[k])) for kk,j in comp.items()])
                if np.isscalar(r_): continue
                Eab=r_[:16].reshape(4,4,M);mxb=r_[16:20]
                for ie,ne in enumerate(names):
                    if ne in('pr','pi'): K[k,ie,jf_]=r_[20 if ne=='pr' else 21]
                    elif ne[0]=='A': K[k,ie,jf_]=sum(v*mxb[a] for a,v in V[ne[1]].items())
                    else: K[k,ie,jf_]=sum(v*x_*Eab[a,b] for a,v in V[ne[0]].items() for b,x_ in V[ne[1]].items())
        o.imag=np.abs(K.imag).max()/np.abs(K).max();K=K.real;o.rowsc=1/np.maximum(np.abs(K[4:]).max((0,2)),1e-300);K=K*o.rowsc[None,:,None];o.K=K
        if m==0: o.reduce0()
        o.nf=o.K.shape[1]
        if verb: print('imag part of coefficients %.1e, axial decoupling %.1e'%(o.imag,getattr(o,'decouple',0)),flush=True)
        # radial stencils with mirror
        Re=np.r_[-Rg[:p][::-1],Rg];n=len(Re);W1=np.zeros((Nr,n));W2=np.zeros((Nr,n))
        for i in range(Nr):
            ie=i+p;hi=min(n,ie+p+1);lo=ie-p;idx=np.arange(lo,hi);w=fornberg(Re[ie],Re[idx],2);W1[i,idx]=w[1];W2[i,idx]=w[2]
        o.w1,o.w2=W1[:,p:-1].copy(),W2[:,p:-1].copy();o.m1=np.zeros((Nr,Nr));o.m2=np.zeros((Nr,Nr));o.m1[:,:p]=W1[:,:p][:,::-1];o.m2[:,:p]=W2[:,:p][:,::-1]
    def band(o,wt):
        typ=['1','1','s','x','ss','sx','xx','s','x','1'];nf,Nx,Ns=o.nf,o.Nx,o.Ns;nb=nf*Nx;n=Ns*nb;kl=ku=o.p*nb+nb-1
        A=np.zeros((2*kl+ku+1,n),complex if any(isinstance(x,complex) for x in wt) else float,order='F');K=o.K.reshape(10,nf,nf,Ns,Nx);C={}
        for k in range(10):
            if wt[k]!=0: C[typ[k]]=C.get(typ[k],0)+wt[k]*K[k]
        z=np.zeros((nf,nf,Ns,Nx));C={t:C.get(t,z) for t in('1','s','x','ss','sx','xx')};I=np.eye(Nx)
        for i in range(Ns):
            f=lambda T,D:es('efx,xy->xeyf',C[T][:,:,i],D)
            b0=f('1',I)+f('x',o.Dx)+f('xx',o.Dxx);b1=f('s',I)+f('sx',o.Dx);b2=f('ss',I)
            for j in range(max(0,i-o.p),min(Ns,i+o.p+1)):
                b=o.w1[i,j]*b1+o.w2[i,j]*b2+(b0 if i==j else 0)
                if o.m1[i,j]!=0 or o.m2[i,j]!=0: b=b+(o.m1[i,j]*b1+o.m2[i,j]*b2)[:,:,::-1]
                b=b.reshape(nb,nb);r0,c0=i*nb,j*nb
                for cc in range(nb): A[kl+ku+r0-(c0+cc):kl+ku+r0-(c0+cc)+nb,c0+cc]=b[:,cc]
        return A,kl,ku
    def mats(o):
        import scipy.sparse as sp
        out=[];typ=['1','1','s','x','ss','sx','xx','s','x','1'];nf,Nx,Ns=o.nf,o.Nx,o.Ns;K=o.K.reshape(10,nf,nf,Ns,Nx);c=sp.csr_matrix
        Is=sp.eye(Ns);I=sp.eye(Nx);F=c(np.eye(Nx)[::-1]);D=c(o.Dx);DX=c(o.Dxx)
        G={'1':sp.kron(Is,I),'s':sp.kron(c(o.w1),I)+sp.kron(c(o.m1),F),'x':sp.kron(Is,D),'ss':sp.kron(c(o.w2),I)+sp.kron(c(o.m2),F),'sx':sp.kron(c(o.w1),D)+sp.kron(c(o.m1),c(o.Dx[:,::-1])),'xx':sp.kron(Is,DX)}
        for g in ([1,0,1,1,1,1,1,0,0,0],[0,1,0,0,0,0,0,1,1,0],[0]*9+[1]):
            r=[];cc=[];d=[]
            for e in range(nf):
                for f in range(nf):
                    m=None
                    for k in range(10):
                        if g[k] and np.any(K[k,e,f]): t=sp.diags(K[k,e,f].ravel())@G[typ[k]];m=t if m is None else m+t
                    if m is None: continue
                    m=m.tocoo();pp=lambda ix,ff:(ix//Nx)*(nf*Nx)+(ix%Nx)*nf+ff;r.append(pp(m.row,e));cc.append(pp(m.col,f));d.append(m.data)
            n=Ns*Nx*nf;out.append(c((np.concatenate(d),(np.concatenate(r),np.concatenate(cc))),shape=(n,n)))
        return out
class LU:
    def __init__(o,A,kl,ku):
        f=lapack.zgbtrf if np.iscomplexobj(A) else lapack.dgbtrf
        o.lu,o.p,info=f(A,kl,ku,overwrite_ab=1);assert info==0,info;o.kl,o.ku=kl,ku
    def solve(o,b):
        f=lapack.zgbtrs if np.iscomplexobj(o.lu) else lapack.dgbtrs
        if np.iscomplexobj(b) and not np.iscomplexobj(o.lu): return o.solve(b.real)+1j*o.solve(b.imag)
        x,info=f(o.lu,o.kl,o.ku,b,o.p);return x
def shift(o,g): return o.band([1.,g,1.,1.,1.,1.,1.,g,g,g*g])
