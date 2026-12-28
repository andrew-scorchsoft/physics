# Method A: explicit second-order solution, Cartesian, no harmonics' algebra used for Q.
# Random polynomial linear solution + random gauge -> nonlinear curvature by finite difference -> solve constraint for the
# spherical part of the second-order metric -> area and volume by quadrature at the stationary edge.  G=1, R=1.
# K from gauge-invariant multipoles of x^i x^j E_ij, x^i x^j B_ij and their time derivatives.
import numpy as np, sympy as sp, itertools, sys
from numpy.polynomial.legendre import leggauss
from scipy.special import sph_harm_y
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 1)
X=sp.symbols('x y z')
def mons(d): return [X[0]**a*X[1]**b*X[2]**(d-a-b) for a in range(d+1) for b in range(d+1-a)]
IJ=[(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]
def randTT(d):
    m=mons(d); un=sp.symbols('c0:%d'%(6*len(m))); H=sp.zeros(3)
    for k,(i,j) in enumerate(IJ):
        e=sum(un[k*len(m)+q]*m[q] for q in range(len(m))); H[i,j]=e; H[j,i]=e
    eqs=[sp.Poly(H.trace(),*X).coeffs()]
    for j in range(3): eqs.append(sp.Poly(sp.expand(sum(sp.diff(H[i,j],X[i]) for i in range(3))),*X).coeffs())
    A=sp.Matrix([[sp.diff(q,v) for v in un] for q in sum(eqs,[])]); ns=A.nullspace()
    v=sum((int(rng.integers(-3,4))*n for n in ns),sp.zeros(len(un),1))
    return H.subs(dict(zip(un,v))).applyfunc(sp.expand)
def randgauge(d):
    xi=[sum(sp.Rational(int(rng.integers(-3,4)),2)*m for m in mons(d)) for _ in range(3)]
    return sp.Matrix(3,3,lambda i,j: sp.diff(xi[i],X[j])+sp.diff(xi[j],X[i]))
def curl(M): 
    e=sp.LeviCivita
    return sp.Matrix(3,3,lambda i,j: sp.expand(sum(e(i,a,b)*sp.diff(M[b,j],X[a]) for a in range(3) for b in range(3) if e(i,a,b)!=0)))
def ric1(h):
    t=h.trace()
    return sp.Matrix(3,3,lambda i,j: sp.expand(sum(sp.diff(h[j,k],X[k],X[i])+sp.diff(h[i,k],X[k],X[j])-sp.diff(h[i,j],X[k],2) for k in range(3))-sp.diff(t,X[i],X[j]))/2)
xx=lambda M: sp.expand(sum(M[i,j]*X[i]*X[j] for i in range(3) for j in range(3)))
# quadrature
nr,nt,nph=14,16,30
rg,rw=leggauss(nr); rg=(rg+1)/2; rw=rw/2
cg,cw=leggauss(nt); ph=2*np.pi*np.arange(nph)/nph
C,P=np.meshgrid(cg,ph,indexing='ij'); S=np.sqrt(1-C**2); n=np.array([S*np.cos(P),S*np.sin(P),C]).reshape(3,-1); w=(np.outer(cw,np.ones(nph))*2*np.pi/nph).ravel()
TH=np.arccos(C).ravel(); PH=P.ravel()
def fn(e):
    f=sp.lambdify(X,e,'numpy'); return lambda p: np.broadcast_to(np.asarray(f(*p),float),p.shape[1:]).copy()
def ev(M,p): 
    return np.array([[fn(M[i,j])(p) for j in range(3)] for i in range(3)])
def proj(f): # -> list (l,m,coef)
    return [(l,m,np.sum(w*f*np.conj(Ylm[l,m]))) for (l,m) in Ylm]
lmax=9; Ylm={(l,m):sph_harm_y(l,m,TH,PH) for l in range(lmax+1) for m in range(-l,l+1)}
NN=(1-rg**2)/2
def Kmod(E,B,Ed,Bd):
    """pi int N sum_lm [phid^2+phi'^2+L phi^2/r^2] for phi=c r x x E, c=2 sqrt2/sqrt(L la)/kappa,  G=1"""
    r=sp.symbols('rr'); tot=0
    # radial dependence: use derivative by chain rule: d/dr (r f)= f + x.grad f
    for F,Fd in ((E,Ed),(B,Bd)):
        f=xx(F); g=sp.expand(f+sum(X[i]*sp.diff(f,X[i]) for i in range(3))); fd=xx(Fd)
        a,b,c=fn(f),fn(g),fn(fd)
        for k,rk in enumerate(rg):
            p=rk*n; va,vb,vc=proj(a(p)*rk),proj(b(p)),proj(c(p)*rk)
            for (l,m,q),(_,_,q1),(_,_,q2) in zip(va,vb,vc):
                if l<2:
                    assert abs(q)+abs(q2)<1e-9; continue
                L=l*(l+1); c2=8/(L*(L-2))/(32*np.pi)
                tot+=np.pi*rw[k]*NN[k]*c2*(abs(q2)**2+abs(q1)**2+L*abs(q)**2/rk**2)
    return tot
def scalarR(h,dh,ddh,e):  # full nonlinear 3d scalar curvature of delta+e h
    g=np.eye(3)[:,:,None]+e*h; gi=np.moveaxis(np.linalg.inv(np.moveaxis(g,2,0)),0,2)
    dg=e*dh; ddg=e*ddh  # dg[i,j,k]=d_k g_ij ; ddg[i,j,k,l]
    Gl=.5*(np.einsum('sbcp->sbcp',dg)+np.einsum('scbp->sbcp',dg)-np.einsum('bcsp->sbcp',dg))
    # R = g^{ac}g^{bd}R_abcd, R_abcd=1/2(d_b d_c g_ad + d_a d_d g_bc - d_a d_c g_bd - d_b d_d g_ac)+g_ef(G^e_bc G^f_ad - G^e_bd G^f_ac)
    t=.5*(np.einsum('adbcp->abcdp',ddg)+np.einsum('bcadp->abcdp',ddg)-np.einsum('bdacp->abcdp',ddg)-np.einsum('acbdp->abcdp',ddg))
    q=np.einsum('efp,ebcp,fadp->abcdp',gi,Gl,Gl)-np.einsum('efp,ebdp,facp->abcdp',gi,Gl,Gl)
    return np.einsum('acp,bdp,abcdp->p',gi,gi,t+q)
def second(f,e=2e-3):
    d=lambda e: (f(e)+f(-e)-2*f(0))/(2*e*e)
    return (4*d(e)-d(2*e))/3
def AV2(hs,src,s,h1f):
    """2nd-order coefficient of A-2V, metric delta+e h+e^2 psi, -2 lap psi = src(r) ; edge r=1+e s"""
    # psi'(r)= -(1/2 r^2) int r^2 src : src is given at rg; fit even polynomial
    co=np.linalg.lstsq(np.array([rg**k for k in range(0,13)]).T,src,rcond=None)[0]
    psi=lambda r: -0.5*sum(c*r**(k+2)/((k+2)*(k+3)) for k,c in enumerate(co))
    dYth={}; 
    s_lm=[(l,m,q) for (l,m,q) in proj(s)] 
    # angular derivatives of s by spectral sum
    st=np.zeros_like(TH); sp_=np.zeros_like(TH); sv=np.zeros_like(TH)
    for l,m,q in s_lm:
        if abs(q)<1e-13: continue
        Y=Ylm[l,m]; sv=sv+(q*Y).real; sp_=sp_+(q*1j*m*Y).real
        cot=np.cos(TH)/np.sin(TH)
        Yp=Ylm[l,m+1] if m+1<=l else 0
        st=st+(q*(m*cot*Y+np.sqrt((l-m)*(l+m+1))*np.exp(-1j*PH)*Yp)).real
    et=np.array([np.cos(TH)*np.cos(PH),np.cos(TH)*np.sin(PH),-np.sin(TH)]); ep=np.array([-np.sin(PH),np.cos(PH),0*PH])
    def met(p,e,rr): return np.eye(3)[:,:,None]*(1+e*e*psi(rr))+e*np.array([[h1f[i][j](p) for j in range(3)] for i in range(3)])
    def f(e):
        rho=1+e*sv; p=rho*n; g=met(p,e,rho)
        a=rho*et+e*st*n; b=rho*np.sin(TH)*ep+e*sp_*n
        q11=np.einsum('ip,ijp,jp->p',a,g,a);q22=np.einsum('ip,ijp,jp->p',b,g,b);q12=np.einsum('ip,ijp,jp->p',a,g,b)
        A=np.sum(w*np.sqrt(q11*q22-q12**2)/np.sin(TH))
        V=0
        for k,x in enumerate(rg):
            r=x*rho; p=r*n; g=met(p,e,r)
            V+=rw[k]*np.sum(w*rho*r**2*np.sqrt(np.linalg.det(np.moveaxis(g,2,0))))
        return A-2*V
    e=4e-3
    d=lambda e: (f(e)+f(-e)-2*f(0))/(2*e*e)
    return (4*d(e)-d(2*e))/3
Z=sp.zeros(3)
if __name__=='__main__':
    for case in ('metric','metric+gauge','momentum','momentum+slice'):
        rng=np.random.default_rng(5)
        T=(randTT(1)+randTT(2)/2+randTT(3)/4)/10
        if case.startswith('metric'):
            h=T; 
            if 'gauge' in case: h=(h+(randgauge(2)+randgauge(3)/2)/20).applyfunc(sp.expand)
            assert sp.expand(sum(sp.diff(h[i,j],X[i],X[j]) for i in range(3) for j in range(3))-sum(sp.diff(h.trace(),v,2) for v in X))==0
            hf=[[fn(h[i,j]) for j in range(3)] for i in range(3)]
            dh=[[[fn(sp.diff(h[i,j],X[k])) for k in range(3)] for j in range(3)] for i in range(3)]
            dd=[[[[fn(sp.diff(h[i,j],X[k],X[q])) for q in range(3)] for k in range(3)] for j in range(3)] for i in range(3)]
            src=[]
            for rk in rg:
                p=rk*n; H=np.array([[f(p) for f in a] for a in hf]); D=np.array([[[f(p) for f in b] for b in a] for a in dh]); DD=np.array([[[[f(p) for f in c] for c in b] for b in a] for a in dd])
                src.append(np.sum(w*second(lambda e: scalarR(H,D,DD,e)))/(4*np.pi))
            src=-np.array(src)       # R1[psi]= -2 lap psi = -R2
            # stationary edge
            p=n; H=ev(h,p); tr=fn(h.trace())(p)
            hnn=np.einsum('ip,jp,ijp->p',n,n,H)
            dnh=np.array([[fn(sum(X[k]*sp.diff(h[i,j],X[k]) for k in range(3)))(p) for j in range(3)] for i in range(3)])
            div=np.array([fn(sum(sp.diff(h[i,j],X[i]) for i in range(3)))(p) for j in range(3)])
            dK=-np.einsum('jp,jp->p',div,n)-(tr-hnn)+.5*np.einsum('ip,jp,ijp->p',n,n,dnh)+hnn+.5*np.einsum('iip->p',dnh)
            s=np.zeros_like(TH)
            for l,m,q in proj(dK):
                if l==1 or abs(q)<1e-12: continue
                s=s-(q*Ylm[l,m]).real/(l*(l+1)-2)
            E=ric1(h); Q=-AV2(h,src,s,hf)/4; K=Kmod(E,Z,Z,curl(E)); Q0=-AV2(h,src,0*s,hf)/4
            Qs=-AV2(h,src,s+.05*Ylm[2,0].real,hf)/4
            print(case,'Q=%.9f K=%.9f Q-K=%.2e | r=1 edge: Q=%.6f | edge moved: Q-Qstat=%.6e (pred %.6e)'%(Q,K,Q-K,Q0,Qs-Q,-.5*4*.05**2/4))
        else:
            k=T
            if 'slice' in case:
                tau=(X[0]**3-3*X[0]*X[1]**2)/30+(X[0]*X[1])/7+(X[2]**4-6*X[2]**2*(X[0]**2+X[1]**2)/2+3*(X[0]**2+X[1]**2)**2/8)/50
                assert sp.expand(sum(sp.diff(tau,v,2) for v in X))==0
                k=(k+sp.Matrix(3,3,lambda i,j: sp.diff(tau,X[i],X[j]))).applyfunc(sp.expand)
            krr=fn(xx(k))(n); tt=sum((0j if l<2 or abs(q)<1e-12 else 0) for l,m,q in proj(krr))
            # subtract dd tau: tau= sum q/(l(l-1)) r^l Y
            Ks=[]
            taup=0
            # build harmonic polynomial tau from the solid-harmonic part by least squares on harmonic polynomials
            basis=[]
            for d in range(2,7):
                m=mons(d); un=sp.symbols('a0:%d'%len(m)); pol=sum(a*b for a,b in zip(un,m))
                cf=sp.Poly(sp.expand(sum(sp.diff(pol,v,2) for v in X)),*X).coeffs()
                for v in sp.Matrix([[sp.diff(q,a) for a in un] for q in cf]).nullspace(): basis.append(sum(a*b for a,b in zip(v,m)))
            M=np.array([fn(xx(sp.Matrix(3,3,lambda i,j: sp.diff(b,X[i],X[j]))))(n) for b in basis]).T
            cof=np.linalg.lstsq(M,krr,rcond=None)[0]
            tau=sum(sp.Float(c,17)*b for c,b in zip(cof,basis))
            k2=(k-sp.Matrix(3,3,lambda i,j: sp.diff(tau,X[i],X[j]))).applyfunc(sp.expand)
            print('   max K_rr on edge after displacement %.1e'%np.max(abs(fn(xx(k2))(n))))
            def Qm(kk):
                f=fn(sum(kk[i,j]**2 for i in range(3) for j in range(3)))
                src=np.array([np.sum(w*f(rk*n))/(4*np.pi) for rk in rg])
                z=fn(sp.Integer(0)); return -AV2(None,src,0*TH,[[z]*3]*3)/4
            B=curl(k)                                    # K_ij=(1/2) d_t g ; B=curl K up to sign, dE/dt=curl B
            Q=Qm(k2); K=Kmod(Z,B,curl(B),Z)
            # predicted extra: (pi/R)[ int phi_I^2 + int P_II (-d2+L/r2)^-1 P_II ]
            ex=0
            bb=fn(xx(B)); ee=fn(xx(k2))
            for q_,rk in zip(rw,rg):
                for (l,m,q) in proj(bb(rk*n)*rk):
                    if l>1: ex+=np.pi*q_*8/(l*(l+1)*(l*(l+1)-2))/(32*np.pi)*abs(q)**2
            kr=xx(k2); g=sp.expand(kr+sum(X[i]*sp.diff(kr,X[i]) for i in range(3))); kf,gf=fn(kr),fn(g)
            for q_,rk in zip(rw,rg):       # w=r^3 K_rr= r*(x x K)
                for (l,m,q),(_,_,q1) in zip(proj(kf(rk*n)*rk),proj(gf(rk*n))):
                    if l>1: L=l*(l+1); ex+=q_*(abs(q1)**2+L*abs(q)**2/rk**2)/(4*L*(L-2))
            print(case,'Q=%.9f K=%.9f Q-K=%.9f predicted %.9f | undisplaced Q=%.9f'%(Q,K,Q-K,ex,Qm(k)))
