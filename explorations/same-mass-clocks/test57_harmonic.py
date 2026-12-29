"""P57 Part A1, harmonic lattice medium. D259, independent tester. Written from FREEZE.md alone.
A real source is put on a periodic cube, the linear equations solved by FFT, fields read off, and
G, gamma, C, mu, alpha_1 extrapolated first in box size (error ~ r^3/L^3 for a difference) then in r (~1/r^2)."""
import numpy as np
c,mus,a,b,g=1.3,0.7,0.2,0.15,0.6
sizes=(96,144,216)
def solver(L):
    k=2*np.pi*np.fft.fftfreq(L); kz=2*np.pi*np.fft.rfftfreq(L)
    s=lambda q:4*np.sin(q/2)**2
    k2=s(k)[:,None,None]+s(k)[None,:,None]+s(kz)[None,None,:]; k2[0,0,0]=1; ik=1/k2; ik[0,0,0]=0
    return lambda src,stiff: np.fft.irfftn(np.fft.rfftn(src)*ik/stiff,s=(L,)*3,axes=(0,1,2))
R=np.array([4,5,6,8,10,12])
h=2                                   # half side of the square current loop
data={}
for L in sizes:
    S=solver(L)
    # point mass m=1: H contains -(1/2)h00 m = -a m phi
    rho=np.zeros((L,)*3); rho[0,0,0]=1
    phi=S(a*rho,c)
    h00=2*a*phi; hxx=2*a*g*phi
    # difference h(r)-h(2r) should be 2G(1/r-1/2r)=G/r
    G=np.array([(h00[r,0,0]-h00[2*r,0,0])*r for r in R])
    gam=np.array([(hxx[r,0,0]-hxx[2*r,0,0])/(h00[r,0,0]-h00[2*r,0,0]) for r in R])
    # moving point mass, current J along x: h0x - its value at 2r, compared with V_x=G J/r
    ux=S(b*rho,mus); h0=b*ux
    K=np.array([(h0[0,r,0]-h0[0,2*r,0])*2*r for r in R])
    # closed square loop in the xy plane, spin along +z. J on the site (symmetrised) so sum J=0
    Jx=np.zeros((L,)*3); Jy=np.zeros((L,)*3)
    for t in range(-h,h):
        for (x,y,ax,s) in ((t,-h,0,1),(t,h,0,-1),(h,t,1,1),(-h,t,1,-1)):
            A=(Jx,Jy)[ax]; e=(1,0) if ax==0 else (0,1)
            A[x%L,y%L,0]+=s/2; A[(x+e[0])%L,(y+e[1])%L,0]+=s/2
    hx=b*S(b*Jx,mus); hy=b*S(b*Jy,mus)
    X=(np.arange(L)+L//2)%L-L//2
    Sz=(X[:,None,None]*Jy-X[None,:,None]*Jx).sum()
    # curl_z h0 on the spin axis at height r. Einstein: h0=-4V, V=G S x r/(2 r^3), curl_z V=G S/r^3 on axis
    curl=np.array([(hy[1,0,r]-hy[-1,0,r])/2-(hx[0,1,r]-hx[0,-1,r])/2 for r in R])
    q=curl*R**3/(-4*Sz)              # = mu*G
    data[L]=(G,gam,K,q)
def boxfit(j):                         # linear in 1/L^3 (three boxes: also report residual)
    Y=np.array([data[L][j] for L in sizes]); x=np.array([1/L**3 for L in sizes])
    A=np.c_[np.ones(3),x]; s,*_=np.linalg.lstsq(A,Y,rcond=None)
    return s[0],abs(Y-A@s).max(0)
def rfit(y,n):                         # powers of 1/r^2
    A=np.stack([R**(-2.*p) for p in range(n)],1); return np.linalg.lstsq(A,y,rcond=None)[0][0]
res=[]
for j,nm in enumerate(('G','gamma','K','mu*G')):
    y,e=boxfit(j); res.append([rfit(y,3),rfit(y,4)]); print(nm,'by r:',np.round(y,8),'box resid',e.max(),'-> extrap 3,4 terms',res[-1])
G=res[0][0]; ga=res[1][0]; C=res[2][0]/G; mu=res[3][0]/G; al=4*(2*mu-1-ga)
al2=-2*C-4*(1+ga)
for nm,v,t in (('G',G,2.4485e-3),('gamma',ga,.6),('C',C,1.04464),('mu (ring, axis curl)',mu,-.26116),('mu=-C/4',-C/4,-.26116),('alpha1 (ring)',al,-8.4893),('alpha1 (point current)',al2,-8.4893)):
    print(f'{nm:24s} {v:.6g} target {t} off by {100*(v/t-1):+.3f}%  {"PASS" if abs(v/t-1)<.02 else "FAIL"}')
