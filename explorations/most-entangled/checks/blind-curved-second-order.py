"""Blind check: second-order value of E = A - c V4 for a gravitational wave in
a round causal diamond in de Sitter, flat or anti-de Sitter space (D = 4, G = 1).

Method. Conformally flat chart g0 = (-dT^2 + drho^2 + rho^2 dO)/Om^2,
Om = 1 + (Lam/12)(rho^2 - T^2). Edge T=0, rho=a. Cones U=T-rho=-a, V=T+rho=a.
Wave in Regge-Wheeler gauge from a master scalar Psi. The cones of the displaced
edge come from the eikonal equation to second order. The second-order metric
matters only through its l=0 part, solved with a mass function and a lapse,
sourced by the sphere average of the quadratic Ricci tensor.
"""
import numpy as np, sympy as sp, math
from numpy.polynomial.legendre import leggauss, Legendre

T, p = sp.symbols('T rho', real=True)

def mode(l, n):
    """polynomial solution of -F_TT + F_pp - l(l+1)F/p^2 = 0, leading T^n p^(l+1)"""
    F, c, k, j = 0, sp.Integer(1), n, 0
    while k >= 0:
        F += c*T**k*p**(l+1+2*j)
        s = l+3+2*j                      # next power of rho
        c = c*sp.Integer(k*(k-1))/(s*(s-1)-l*(l+1)); k -= 2; j += 1
    return sp.expand(F)

class GaugeWave:
    """Regge-Wheeler wave plus L_xi g0 for an arbitrary vector of the same parity.
    even: xi = (al Y, be Y, ch Y', 0);  odd: xi^phi = et Y'/sin(theta)"""
    def __init__(s, l, parity, Psi, Lam, al=0, be=0, ch=0, et=0):
        s.l, s.par, s.Psi = l, parity, Psi
        Om = 1 + sp.nsimplify(Lam)/12*(p**2-T**2); q=Om**-2; B=p**2*q; r=p/Om; W=r*Psi; L=l*(l+1)
        dU = lambda f: (sp.diff(f,T)-sp.diff(f,p))/2
        dV = lambda f: (sp.diff(f,T)+sp.diff(f,p))/2
        D=lambda f: al*sp.diff(f,T)+be*sp.diff(f,p)
        if parity=='even':
            hUU = dU(Om**2*dU(W))/Om**2; hVV = dV(Om**2*dV(W))/Om**2
            K = -2*Om**2*(dU(r)*dV(Psi)+dV(r)*dU(Psi)) + sp.Rational(L,2)/r*Psi
            fs=[hUU+hVV-D(q)-2*q*sp.diff(al,T), hVV-hUU-q*sp.diff(al,p)+q*sp.diff(be,T), r**2*K+D(B),
                hUU+hVV+D(q)+2*q*sp.diff(be,p), -q*al+B*sp.diff(ch,T), q*be+B*sp.diff(ch,p), 2*B*ch]
        else: fs=[sp.diff(W,p)/2+B*sp.diff(et,T), sp.diff(W,T)/2+B*sp.diff(et,p), B*et]
        s.fn=[]
        for f in fs:
            f=sp.sympify(f); f=sp.factor(sp.cancel(f)) if f.is_rational_function(T,p) else f
            ds=[f, sp.diff(f,T), sp.diff(f,p), sp.diff(f,T,2), sp.diff(f,T,p), sp.diff(f,p,2)]
            s.fn.append(sp.lambdify((T,p), ds, 'numpy', cse=True))
    comps=lambda s,t,r: Wave.comps(s,t,r)

class Wave:
    def __init__(s, l, parity, Psi, Lam):
        s.l, s.par, s.Psi = l, parity, Psi
        Om = 1 + sp.nsimplify(Lam)/12*(p**2-T**2); r = p/Om; W = r*Psi; L = l*(l+1)
        dU = lambda f: (sp.diff(f,T)-sp.diff(f,p))/2
        dV = lambda f: (sp.diff(f,T)+sp.diff(f,p))/2
        if parity == 'even':
            hUU = sp.together(dU(Om**2*dU(W))/Om**2); hVV = sp.together(dV(Om**2*dV(W))/Om**2)
            K = -2*Om**2*(dU(r)*dV(Psi)+dV(r)*dU(Psi)) + sp.Rational(L,2)/r*Psi
            fs = [hUU+hVV, hVV-hUU, sp.cancel(r**2*K)]          # hTT=hpp, hTp, angular
        else:
            fs = [sp.diff(W,p)/2, sp.diff(W,T)/2]               # h_T, h_rho
        s.fn = []
        for f in fs:
            f = sp.factor(sp.cancel(f))
            ds = [f, sp.diff(f,T), sp.diff(f,p), sp.diff(f,T,2), sp.diff(f,T,p), sp.diff(f,p,2)]
            s.fn.append(sp.lambdify((T,p), ds, 'numpy', cse=True))
    def comps(s, t, r):
        return [np.array([np.broadcast_to(np.asarray(q,float), t.shape) for q in f(t,r)]) for f in s.fn]

def Ylm(l, x):
    """normalised Y_l0 and its first four theta-derivatives, x = cos(theta)"""
    P = Legendre.basis(l)*math.sqrt((2*l+1)/(4*math.pi))
    s = np.sqrt(1-x*x); d = [P.deriv(k)(x) if k else P(x) for k in range(5)]
    return [d[0], -s*d[1], s*s*d[2]-x*d[1], -s**3*d[3]+3*s*x*d[2]+s*d[1],
            s**4*d[4]-6*s*s*x*d[3]+3*(x*x-s*s)*d[2]+x*d[1]-s*s*d[2]]

def metric_h(w, t, r, x):
    """h, dh, ddh in coordinates (T,rho,theta,phi)."""
    n = t.size; th_s = np.sqrt(1-x*x); th_c = x
    h = np.zeros((4,4,n)); dh = np.zeros((4,4,4,n)); dd = np.zeros((4,4,4,4,n))
    Y = Ylm(w.l, x); C = w.comps(t, r)
    def put(a, b, F, A):       # F: jets in (T,rho); A: theta jet (0,1,2)
        for (i,j) in {(a,b),(b,a)}:
            h[i,j] = F[0]*A[0]
            dh[0,i,j]=F[1]*A[0]; dh[1,i,j]=F[2]*A[0]; dh[2,i,j]=F[0]*A[1]
            dd[0,0,i,j]=F[3]*A[0]; dd[0,1,i,j]=dd[1,0,i,j]=F[4]*A[0]; dd[1,1,i,j]=F[5]*A[0]
            dd[0,2,i,j]=dd[2,0,i,j]=F[1]*A[1]; dd[1,2,i,j]=dd[2,1,i,j]=F[2]*A[1]
            dd[2,2,i,j]=F[0]*A[2]
    s, c = th_s, th_c
    if w.par == 'even':
        put(0,0,C[0],Y); put(1,1,C[3] if len(C)>3 else C[0],Y); put(0,1,C[1],Y); put(2,2,C[2],Y)
        S=[s*s,2*s*c,2*(c*c-s*s)]
        put(3,3,C[2],[S[0]*Y[0], S[1]*Y[0]+S[0]*Y[1], S[2]*Y[0]+2*S[1]*Y[1]+S[0]*Y[2]])
        if len(C)>3:                       # gauge part: h_Atheta and the 2 B ch grad grad Y piece
            put(0,2,C[4],Y[1:4]); put(1,2,C[5],Y[1:4])
            h2,dh2,dd2=h.copy(),dh.copy(),dd.copy(); a=slice(2,4)
            sc=[s*c, c*c-s*s, -4*s*c]
            put(2,2,C[6],Y[2:5]); put(3,3,C[6],[sc[0]*Y[1], sc[1]*Y[1]+sc[0]*Y[2], sc[2]*Y[1]+2*sc[1]*Y[2]+sc[0]*Y[3]])
            for i in(2,3): h[i,i]+=h2[i,i]; dh[:,i,i]+=dh2[:,i,i]; dd[:,:,i,i]+=dd2[:,:,i,i]
    else:
        A=[s*Y[1], c*Y[1]+s*Y[2], -s*Y[1]+2*c*Y[2]+s*Y[3]]
        put(0,3,C[0],A); put(1,3,C[1],A)
        if len(C)>2:
            put(2,3,C[2],[s*Y[2]-c*Y[1], s*Y[3]+s*Y[1], c*Y[3]+s*Y[4]+c*Y[1]+s*Y[2]])
    return h, dh, dd

def background(Lam, t, r, x):
    n=t.size; g=np.zeros((4,4,n)); dg=np.zeros((4,4,4,n)); dd=np.zeros((4,4,4,4,n))
    k=Lam/12; O=1+k*(r*r-t*t); O1=[-2*k*t, 2*k*r]; O2=[[-2*k,0],[0,2*k]]
    q=O**-2; q1=[-2*O**-3*o for o in O1]
    q2=[[6*O**-4*O1[i]*O1[j]-2*O**-3*O2[i][j] for j in range(2)] for i in range(2)]
    R=[r*r,2*r,2.0]; s2=1-x*x; sc=2*x*np.sqrt(s2); cc=2*(x*x-s2)
    e=[0*r,1+0*r]
    for a,sg in((0,-1),(1,1)):
        g[a,a]=sg*q
        for i in range(2):
            dg[i,a,a]=sg*q1[i]
            for j in range(2): dd[i,j,a,a]=sg*q2[i][j]
    B=q*R[0]; B1=[q1[0]*R[0], q1[1]*R[0]+q*R[1]]
    B2=[[q2[0][0]*R[0], q2[0][1]*R[0]+q1[0]*R[1]],[0,q2[1][1]*R[0]+2*q1[1]*R[1]+q*R[2]]]; B2[1][0]=B2[0][1]
    for a,S in((2,[1+0*x,0*x,0*x]),(3,[s2,sc,cc])):
        g[a,a]=B*S[0]; dg[2,a,a]=B*S[1]; dd[2,2,a,a]=B*S[2]
        for i in range(2):
            dg[i,a,a]=B1[i]*S[0]; dd[i,2,a,a]=dd[2,i,a,a]=B1[i]*S[1]
            for j in range(2): dd[i,j,a,a]=B2[i][j]*S[0]
    return g,dg,dd

def ricci_orders(g0,g1):
    """Ricci of g0+eps h: list of the eps^0, eps^1, eps^2 parts."""
    g,dg,dd=[ [a,b] for a,b in zip(g0,g1)]
    n=g[0].shape[-1]; ein=np.einsum
    i0=np.moveaxis(np.linalg.inv(np.moveaxis(g[0],-1,0)),0,-1)
    i1=-ein('abn,bcn,cdn->adn',i0,g[1],i0); i2=-ein('abn,bcn,cdn->adn',i1,g[1],i0)
    I=[i0,i1,i2]
    G=[ein('bdcn->dbcn',D)+ein('cdbn->dbcn',D)-D for D in dg]          # lower, 2*Gamma_dbc
    dGl=[ein('ebdcn->edbcn',D)+ein('ecdbn->edbcn',D)-D for D in dd]
    dI=[np.zeros((4,4,4,n)) for _ in range(3)]
    for a in range(3):
        for b in range(2):
            for c in range(3):
                if a+b+c<3: dI[a+b+c]-=ein('acn,ecdn,dbn->eabn',I[a],dg[b],I[c])
    Gam=[np.zeros((4,4,4,n)) for _ in range(3)]; dGam=[np.zeros((4,4,4,4,n)) for _ in range(3)]
    for a in range(3):
        for b in range(2):
            if a+b<3:
                Gam[a+b]+=.5*ein('adn,dbcn->abcn',I[a],G[b])
                dGam[a+b]+=.5*(ein('eadn,dbcn->eabcn',dI[a],G[b])+ein('adn,edbcn->eabcn',I[a],dGl[b]))
    R=[]
    for k in range(3):
        X=ein('ccabn->abn',dGam[k])-ein('bcacn->abn',dGam[k])
        for a in range(k+1):
            X+=ein('ccdn,dabn->abn',Gam[a],Gam[k-a])-ein('cbdn,dacn->abn',Gam[a],Gam[k-a])
        R.append(X)
    return R

class Diamond:
    def __init__(s, Lam, a=1.0, N=24, Nth=16):
        s.Lam,s.a,s.N=Lam,a,N; s.x,s.wx=leggauss(Nth); s.wO=2*math.pi*s.wx
        s.g,s.gw=leggauss(N)
        s.R=a/(1+Lam*a*a/12); s.f=1-Lam*s.R**2/3; s.c=3*s.f/s.R**2
    fr=lambda s,r:1-s.Lam*r*r/3
    def rstar(s,r):
        q=s.Lam/3
        if q>0: k=math.sqrt(q); return np.arctanh(k*r)/k
        if q<0: k=math.sqrt(-q); return np.arctan(k*r)/k
        return 1.0*r
    def conf(s,y):              # static null coordinate -> conformal null coordinate, derivative
        q=s.Lam/3
        if q>0: k=math.sqrt(q); th=np.tanh(k*y/2); return 2*th/k, 1-th*th
        if q<0: k=math.sqrt(-q); th=np.tan(k*y/2); return 2*th/k, 1+th*th
        return 1.0*y, 1+0*y
    def rofs(s,x):
        q=s.Lam/3
        if q>0: k=math.sqrt(q); return np.tanh(k*x)/k
        if q<0: k=math.sqrt(-q); return np.tan(k*x)/k
        return x
    # ---- l=0 second-order source at static (t,r): (T_tt, T_r*r*, T_tr*) x 8 pi
    def source(s,w,t,r):
        sh=t.shape; t=t.ravel(); r=r.ravel(); rs=s.rstar(r)
        U,dU=s.conf(t-rs); V,dV=s.conf(t+rs); TT=(U+V)/2; P=(V-U)/2
        nt=s.x.size; t4=np.repeat(TT,nt); p4=np.repeat(P,nt); x4=np.tile(s.x,TT.size)
        g=background(s.Lam,t4,p4,x4); h=metric_h(w,t4,p4,x4)
        R=ricci_orders(g,h)
        s.res=(np.abs(R[0]-s.Lam*g[0]).max(), np.abs(R[1]-s.Lam*h[0]).max(), np.abs(R[1]).max())
        S=-R[2]; av=lambda q:(q.reshape(-1,nt)@s.wO)/(4*math.pi)
        g0=g[0]; tr=sum(S[i,i]/g0[i,i] for i in range(4))
        stt=av(S[0,0]-.5*g0[0,0]*tr); spp=av(S[1,1]-.5*g0[1,1]*tr); stp=av(S[0,1])
        uu=(stt-2*stp+spp)/4*dU**2; vv=(stt+2*stp+spp)/4*dV**2; uv=(stt-spp)/4*dU*dV
        return (uu+2*uv+vv).reshape(sh),(uu-2*uv+vv).reshape(sh),(vv-uu).reshape(sh)
    def dV4_h2(s,w):
        """change of V4 from the l=0 second-order metric, edge held at t=0, areal radius R"""
        g,gw,R=s.g,s.gw,s.R; Rs=s.rstar(R); out=0
        y=(g+1)/2; yw=gw/2
        for sg in(1,-1):
            r1=R*y; t1=sg*(Rs-s.rstar(r1))
            rr=np.outer(r1,y); tt=np.repeat(t1[:,None],y.size,1)
            tt_,rr_,_=s.source(w,tt,rr); f=s.fr(rr)
            m_r=.5*rr**2*tt_/f; psi_r=.5*rr*(tt_+rr_)/f**2
            m=(m_r@yw)*r1; psi=(psi_r@yw)*r1; f1=s.fr(r1)
            out+=np.sum(R*yw*4*math.pi/3*r1**3*(2*m/(r1*f1**2)-psi/f1))
            # bulk: int dt int dr psi_r 4pi/3 (Rt^3-r^3)
            t2=sg*Rs*y; Rt=s.rofs(Rs-np.abs(t2)); rr=np.outer(Rt,y); tt=np.repeat(t2[:,None],y.size,1)
            tt_,rr_,_=s.source(w,tt,rr); f=s.fr(rr); psi_r=.5*rr*(tt_+rr_)/f**2
            out+=np.sum(Rs*yw*Rt*((psi_r*4*math.pi/3*(Rt[:,None]**3-rr**3))@yw))
        return out
    # ---- cones and edge; displacement (dT, drho) = eps (s, q) Y in the conformal chart
    def quad(s,w,q=0.,sT=0.):
        """eps^1 max and eps^2 part of (A, V4) from h and the displacement (no h2)"""
        a,Lam=s.a,s.Lam; nt=s.x.size; x=s.x; Y=Ylm(w.l,x); sn=np.sqrt(1-x*x)
        def fields(t,r):
            t4=np.repeat(t,nt);p4=np.repeat(r,nt);x4=np.tile(x,t.size)
            return background(Lam,t4,p4,x4),metric_h(w,t4,p4,x4)
        # area
        (g0,dg,ddg),(h,dh,_)=fields(np.zeros(1),np.array([a]))
        xi=[sT*Y[0],q*Y[0]]; xt=[sT*Y[1],q*Y[1]]
        def G(i,j):
            z=[g0[i,j], h[i,j]+sum(xi[A]*dg[A,i,j] for A in(0,1)),
               sum(xi[A]*dh[A,i,j] for A in(0,1))+.5*sum(xi[A]*xi[B]*ddg[A,B,i,j] for A in(0,1) for B in(0,1))]
            return z
        tt=G(2,2); pp=G(3,3); tp=G(2,3)
        for A in(0,1):
            z=G(A,2); tt[1]=tt[1]+2*z[0]*xt[A]; tt[2]=tt[2]+2*z[1]*xt[A]
            z=G(A,3); tp[1]=tp[1]+z[0]*xt[A]; tp[2]=tp[2]+z[1]*xt[A]
            for B in(0,1): tt[2]=tt[2]+g0[A,B]*xt[A]*xt[B]
        D0=tt[0]*pp[0]; D1=(tt[1]*pp[0]+tt[0]*pp[1])/D0; D2=(tt[2]*pp[0]+tt[1]*pp[1]+tt[0]*pp[2]-tp[1]**2)/D0
        dA=np.sqrt(D0)/sn
        A1=dA*D1/2; A2=np.sum(s.wO*dA*(D2/2-D1**2/8))
        # bulk volume
        y=(s.g+1)/2; yw=s.gw/2; V2=0
        for sg in(1,-1):
            t=np.repeat(a*y,y.size); r=(np.outer(a*(1-y),y)).ravel(); W=(np.outer(a*yw*a*(1-y),yw)).ravel()
            (g0,_,_),(h,_,_)=fields(sg*t,r)
            gi=np.array([1/g0[i,i] for i in range(4)]); mix=gi[:,None]*h
            tr=np.einsum('iin->n',mix); tr2=np.einsum('ijn,jin->n',mix,mix)
            sq=np.sqrt(-np.prod([g0[i,i] for i in range(4)],0)).reshape(-1,nt)/sn
            V2+=np.sum(W[:,None]*s.wO*sq*(tr**2/8-tr2/4).reshape(-1,nt))
        # cones. sg=+1: V=a+eps v1+.., running in U; sg=-1: time mirror (U -> -V), same formulas
        b=[]; V1edge=[]
        for sg in(1,-1):
            # affine parameter: z in (-a,a), T=sg*(a+z)/2, rho=(a-z)/2
            disp=q+sg*sT; other=sg*sT-q        # eps-displacement of "V" and "U" seen from this cone
            def cone(z):
                (g0,dg,_),(h,dh,_)=fields(sg*(a+z)/2,(a-z)/2)
                h=h.copy(); dh=dh.copy(); dg=dg.copy()
                if sg<0:
                    h[0]*=-1; h[:,0]*=-1; dh[:,0]*=-1; dh[:,:,0]*=-1; dh[0]*=-1
                    dg[:,0]*=-1; dg[:,:,0]*=-1; dg[0]*=-1
                F=lambda q_:q_.reshape(-1,nt)
                hUU=F(h[0,0]-2*h[0,1]+h[1,1])/4; hUV=F(h[0,0]-h[1,1])/4
                d=lambda M:(M[0]+M[1])/2          # d/dV
                hUU_V=F(d(dh)[0,0]-2*d(dh)[0,1]+d(dh)[1,1])/4
                Om2=1/F(g0[1,1]); Om2_V=-F(d(dg)[1,1])*Om2**2
                hUt=F(h[0,2]-h[1,2])/2; hUp=F(h[0,3]-h[1,3])/2
                gt=1/F(g0[2,2]); gp=1/F(g0[3,3])
                w0=F(np.sqrt(g0[2,2]*g0[3,3]))/Om2/2/sn
                w0V=w0*(F(d(dg)[2,2])/F(g0[2,2])+F(d(dg)[1,1])*Om2)
                tr=sum(F(h[i,i]/g0[i,i]) for i in range(4))
                return dict(hUU=hUU,hUV=hUV,hUU_V=hUU_V,Om2=Om2,Om2_V=Om2_V,hUt=hUt,hUp=hUp,gt=gt,gp=gp,w0=w0,w0V=w0V,tr=tr,
                            rad=Om2*np.where(True,hUU,0))
            z=a*s.g; zw=a*s.gw; c=cone(z)
            # v1 = [disp + int Om^2 hUU] ; angular part is Y for even parity, zero for odd
            def v1at(zz):
                zz=np.atleast_1d(zz); yy=(s.g+1)/2
                nodes=-a+np.outer(zz+a,yy); cc=cone(nodes.ravel())
                cf=(cc['rad']*Y[0]*s.wO).sum(1).reshape(nodes.shape)  # project on Y (normalised)
                return disp+((zz+a)[:,None]*s.gw/2*cf).sum(1)
            def v2p(zz):
                cc=cone(zz.ravel()); A=v1at(zz.ravel())[:,None]; v=A*Y[0]; vt=A*Y[1]
                O2=cc['Om2']; vU=O2*cc['hUU']
                # g^{ab}S_aS_b=0, S=V-v, g^{UV}=-2 Om^2:  4 O2 v2_U + rest = 0
                hVV=4*O2**2*cc['hUU']; hVV_V=8*O2*cc['Om2_V']*cc['hUU']+4*O2**2*cc['hUU_V']
                hUVup=4*O2**2*cc['hUV']; hVt=-2*O2*cc['gt']*cc['hUt']
                hh=8*O2**2*(-2*O2)*cc['hUU']*cc['hUV']+4*O2**2*(cc['gt']*cc['hUt']**2+cc['gp']*cc['hUp']**2)
                rest=4*cc['Om2_V']*v*vU-hVV_V*v+2*hUVup*vU+2*hVt*vt+cc['gt']*vt**2+hh
                return -rest/(4*O2)
            A=v1at(z)[:,None]; v=A*Y[0]
            B=np.sum(zw[:,None]*s.wO*(.5*c['tr']*c['w0']*v+.5*c['w0V']*v**2))
            # int dz w0(z) v2(z) = int dz' v2'(z') W(z') + v2(-a) W(-a), W(z)=int_z^a w0
            def Wt(zz):
                yy=(s.g+1)/2; nodes=zz[:,None]+np.outer(a-zz,yy); r=(a-nodes)/2
                O=1+Lam/12*(r**2-((a+nodes)/2)**2); return ((a-zz)[:,None]*s.gw/2*(r**2/O**4/2)).sum(1)
            B+=np.sum(zw[:,None]*s.wO*Wt(z)[:,None]*v2p(z))
            ce=cone(np.array([-a])); vUe=ce['rad'][0]
            B+=Wt(np.array([-a]))[0]*np.sum(s.wO*(-vUe*other*Y[0]))
            V2+=B; b.append(disp); w0e=ce['w0'][0]
        # corner: -w0 v1 u1 with v1=b[0] Y, u1=-b[1] Y
        V2+=np.sum(s.wO*w0e*Y[0]**2)*b[0]*b[1]
        return A1,A2,V2

def E2_wave(D, w):
    """returns E2 at the stationary edge, its displacement q, the tau-source, tau-Hessian and H"""
    e=lambda q,t:(lambda z:z[1]-D.c*z[2])(D.quad(w,q,t))
    e0=e(0,0); ep,em=e(1,0),e(-1,0); tp,tm=e(0,1),e(0,-1)
    bq=(ep-em)/2; H=(ep+em)/2-e0
    return e0-bq**2/4/H-D.c*D.dV4_h2(w), -bq/2/H, (tp-tm)/2, (tp+tm)/2-e0, H

def K_can(D, l, Psi):
    """2 pi x conformal Killing charge of the canonically normalised master scalar (G=1), at T=0"""
    N=math.factorial(l+2)/math.factorial(l-2)/(64*math.pi)
    y=D.a*(D.g+1)/2; yw=D.a*D.gw/2; f=lambda e:sp.lambdify((T,p),e,'numpy')(0*y,y)
    return 2*math.pi*N*np.sum(yw*(D.a**2-y**2)/(2*D.a)*.5*(f(sp.diff(Psi,T))**2+f(sp.diff(Psi,p))**2+l*(l+1)*f(Psi)**2/y**2))
