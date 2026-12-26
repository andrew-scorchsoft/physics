# Independent checks. Background: scipy DOP853 in ln r. (A) consistent P1 FEM in mass coord (Rayleigh-Ritz) for omega^2.
# (B) N mass shells: Newton-minimise E+Pext V, Hessian sign, finite-amplitude energy test.
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh_tridiagonal, eigvals_banded, eig_banded, solveh_banded
FP=4*np.pi
gx,gw=np.polynomial.legendre.leggauss(4);gx=(gx+1)/2;gw=gw/2
def background(J,dh,cb,hend,N):
    """list of layers: dict(m nodes, r nodes, dense r(m), rho(m), c2) truncated at h=hend"""
    out=[];h=0.;rho0=1.;first=True;r=m=None
    ntot=[]
    for k in range(len(dh)):
        if k>0 and J[k]>0:
            if h+J[k]>=hend: break
            h+=J[k]
        w=min(dh[k],hend-h)
        if w<=1e-11:break  # rounding could leave an empty layer (gave NaN, false "stable")
        c2=cb[k]
        if first:
            r=1e-4*np.sqrt(c2)*min(1,np.sqrt(w));h0=2*np.pi/3*r*r/c2;m=FP/3*r**3*(1-0.6*h0);y0=[np.log(r),np.log(m)];hs=h+h0
        else: y0=[np.log(r),np.log(m)];hs=h
        # independent variable h ; adaptive
        def f(hh,y):
            r_=np.exp(y[0]);m_=np.exp(y[1]);g=c2*r_/m_
            return [g,g*FP*np.exp(3*y[0]-hh-y[1])]
        s=solve_ivp(f,(hs,h+w),y0,method='DOP853',rtol=1e-11,atol=1e-12,dense_output=True)
        out.append(dict(sol=s.sol,h0=hs,h1=h+w,c2=c2,first=first,k=k))
        r=np.exp(s.y[0,-1]);m=np.exp(s.y[1,-1]);h+=w;first=False
    return out,r,m
def spectrum(J,dh,cb,hend,N=400,ca=None,slow=False,vec=False):
    ca=cb if ca is None else ca
    L,R,M=background(J,dh,cb,hend,N)
    diagK=[0.];offK=[];diagB=[0.];offB=[] # node0 = centre, removed
    pr=None
    for l in L:
        a2=ca[l['k']]
        # nodes : uniform in combination of m^(1/3) and h
        tt=np.linspace(0,1,4001);hh=l['h0']+(l['h1']-l['h0'])*tt**2 if l['first'] else np.linspace(l['h0'],l['h1'],4001)
        if not l['first']:  # refine start in case of rapid change
            hh=np.unique(np.concatenate([hh,l['h0']+(l['h1']-l['h0'])*np.logspace(-9,0,2000)]))
        Y=l['sol'](hh);lr,lm=Y
        s=np.concatenate([[0],np.cumsum(np.abs(np.diff(lr))*np.where(l['first'],np.minimum(1,np.exp(lr[1:]-lr[-1])*3),1)+np.abs(np.diff(hh))*.3+.3*np.abs(np.diff(lm))*np.where(l['first'],np.exp((lm[1:]-lm[-1])/3),1))])
        n=max(4,int(np.ceil(N*min(1,s[-1]/3))));h_n=np.interp(np.linspace(0,s[-1],n+1),s,hh)
        m_n=np.exp(l['sol'](h_n)[1])
        if not l['first'] and pr is not None:
            # jump (or none) at interface
            r0=np.exp(l['sol'](l['h0'])[0]);dv=np.exp(l['h0'])-np.exp(pr)
            if dv>1e-12 and not slow:
                k=m_n[0]/(FP*r0**4*dv);diagK[-1]+=k;diagK.append(k);offK.append(-k);diagB.append(0);offB.append(0.)
        if l['first']:
            # central ball element eta=eta1*m/m1
            m1=m_n[0];r1=np.exp(l['sol'](h_n[0])[0]);
            diagK[0]=a2/m1-4/(16*np.pi**2)*m1*m1/r1**7/3*0 - (m1/(4*np.pi**2*r1**7))*m1*.5
            diagB[0]=m1/r1**4/(16*np.pi**2)*3/5
        # element quadrature with dm; r(m),rho(m) through h(m) inversion by Newton/dense interpolation
        dm=np.diff(m_n);mq=m_n[:-1,None]+dm[:,None]*gx
        # invert m->h: start from interpolation then Newton
        H=np.interp(mq.ravel(),np.exp(lm),hh)
        for _ in range(6):
            y=l['sol'](H);mm=np.exp(y[1]);g=l['c2']*np.exp(y[0])/mm;d=(np.log(mq.ravel())-y[1])/(g*FP*np.exp(3*y[0]-H-y[1]));H=np.clip(H+d,l['h0'],l['h1'])
        rq=np.exp(l['sol'](H)[0]).reshape(mq.shape);rho=np.exp(-H).reshape(mq.shape)
        e2=(gw*rho**2*a2).sum(1)/dm; q=mq/(4*np.pi**2*rq**7);b=1/(16*np.pi**2*rq**4)
        A=lambda F:((F*gw*(1-gx)**2).sum(1)*dm,(F*gw*gx*(1-gx)).sum(1)*dm,(F*gw*gx**2).sum(1)*dm)
        qa,qb,qc=A(q);ba,bb,bc=A(b)
        for i in range(len(dm)):
            diagK[-1]+=e2[i]-qa[i];offK.append(-e2[i]-qb[i]);diagK.append(e2[i]-qc[i])
            diagB[-1]+=ba[i];offB.append(bb[i]);diagB.append(bc[i])
        pr=l['h1']
    dK,oK,dB,oB=map(np.array,(diagK,offK,diagB,offB))
    # rescale eta by r-ish: use sqrt(diagB) with floor for zero-mass duplicates (none have zero after assembly)
    s=1/np.sqrt(dB);dK=dK*s*s;oK=oK*s[1:]*s[:-1];dB=dB*s*s;oB=oB*s[1:]*s[:-1]
    # lowest generalized eigenvalue by inertia bisection (Sturm count of K - w B)
    def neg(w):
        c=0;d=1.
        D=dK-w*dB;O=oK-w*oB
        d=D[0];c=d<0
        for i in range(1,len(D)):
            if d==0:d=1e-300
            d=D[i]-O[i-1]**2/d;c+=d<0
        return int(c)
    n0=neg(0.)
    if not vec: return n0,len(dK),M/R
    # eigenvalue
    hi=1.
    while neg(hi)==0:hi*=2
    lo=-1.
    while neg(lo)>0:lo*=2
    for _ in range(60):
        md=(lo+hi)/2
        if neg(md)>0:hi=md
        else:lo=md
    return n0,hi*R**3/M,M/R   # omega^2 in units GM/R^3
def crit(J,dh,cb,lo,hi,N,ca=None,slow=False,it=30):
    for _ in range(it):
        md=(lo+hi)/2
        if spectrum(J,dh,cb,md,N,ca,slow)[0]>0:hi=md
        else:lo=md
    return lo,spectrum(J,dh,cb,lo,N,ca,slow)[2]
if __name__=='__main__':
    print('isothermal: omega^2 R^3/GM vs truncation')
    for h in (1.,2.,2.5,2.6,2.63,2.64,2.642,2.643,2.65,2.7,3.):
        print(h,[spectrum([0],[9.],[1.],h,N,vec=True)[1:] for N in(100,200,400)])
    for N in (100,200,400,800): print('crit',N,crit([0],[9.],[1.],2.,3.2,N))
