"""1+1 dilaton gravity with a matter field whose mass feeds back on the geometry (metric e^{2rho}, dilaton phi, matter f).
Ht = -Pphi Prho/2 - 2 phi'rho' + 2 phi'' + (Pf^2+f'^2)/2 + e^{2rho} W, W = .5 phi^2 -.3 + .5(1+phi) f^2 ;  D = P.phi' - Prho'
H[N]=int N e^{-rho} Ht. Continuum: {H[N],H[M]} = D[e^{-2rho}(N M'-M N')].  Lattice: central differences, L periodic sites."""
import numpy as np
W=lambda p,f:.5*p**2-.3+.5*(1+p)*f**2
d=lambda u,a:(np.roll(u,-1,-1)-np.roll(u,1,-1))/(2*a)
d2=lambda u,a:(np.roll(u,-1,-1)-2*u+np.roll(u,1,-1))/a**2
def con(z,a):
    p,r,f,Pp,Pr,Pf=z
    H=np.exp(-r)*(-Pp*Pr/2-2*d(p,a)*d(r,a)+2*d2(p,a)+.5*(Pf**2+d(f,a)**2)+np.exp(2*r)*W(p,f))
    return H, Pp*d(p,a)+Pr*d(r,a)+Pf*d(f,a)-d(Pr,a)
def gradH(z,N,a):      # hand gradient of sum a N H, divided by a
    p,r,f,Pp,Pr,Pf=z; n=N*np.exp(-r); e=np.exp(2*r)
    core=-Pp*Pr/2-2*d(p,a)*d(r,a)+2*d2(p,a)+.5*(Pf**2+d(f,a)**2)+e*W(p,f)
    return np.array([2*d(n*d(r,a),a)+2*d2(n,a)+n*e*(p+.5*f**2), -n*core+2*d(n*d(p,a),a)+2*n*e*W(p,f),
                     -d(n*d(f,a),a)+n*e*(1+p)*f, -n*Pr/2,-n*Pp/2,n*Pf])
def jac(z,a):          # full jacobian of (H_i,D_i) by complex step
    L=z.shape[1]; Z=np.repeat(z[None].astype(complex),6*L,0).reshape(6*L,6,L)
    for c in range(6):
        for i in range(L): Z[c*L+i,c,i]+=1e-30j
    H,D=con(np.moveaxis(Z,1,0),a); return np.concatenate([H,D],1).imag.T/1e-30
def project(z,a):      # smooth least-change projection onto H_i=D_i=0
    L=z.shape[1]; k=np.fft.fftfreq(L,1/L); K=np.real(np.fft.ifft(np.fft.fft(np.eye(L),axis=0)/(1+k[:,None]**2)**2,axis=0))
    KK=np.kron(np.eye(6),K); 
    for it in range(12):
        c=np.concatenate(con(z,a)); 
        if abs(c).max()<1e-11: break
        J=jac(z,a); G=J@KK
        z=z-(KK@J.T@np.linalg.lstsq(G@J.T,c,rcond=1e-13)[0]).reshape(6,L)
    return z,abs(np.concatenate(con(z,a))).max()
def start(L):
    x=2*np.pi*np.arange(L)/L
    return x,x[1],np.array([.4+.3*np.cos(x),.2*np.sin(x),.4*np.sin(x+.5),.5+.1*np.cos(x),.6+.2*np.sin(x),.3*np.cos(x)])
def flow(z,N,s,a,n):
    X=lambda z:(lambda g:np.concatenate([g[3:],-g[:3]]))(gradH(z,N,a)); h=s/n
    for _ in range(n):
        A=X(z);B=X(z+h/2*A);C=X(z+h/2*B);D=X(z+h*C); z=z+h/6*(A+2*B+2*C+D)
    return z
old=None
print("A: bracket minus D[..] on the lattice constraint surface.  B: smeared constraint violation / s after a finite advance from a consistent state")
for L in (16,32,64,96):
    x,a,z=start(L); N=np.exp(np.cos(x-2)-1);M=np.exp(np.cos(x-3.5)-1)
    z,res=project(z,a)
    J=jac(z,a); g=gradH(z,N,a); assert np.abs((N@J[:L]).reshape(6,L)-g).max()<1e-9*np.abs(g).max()
    gM=gradH(z,M,a); A=a*(np.sum(g[:3]*gM[3:])-np.sum(g[3:]*gM[:3]))-a*np.sum(con(z,a)[1]*np.exp(-2*z[1])*(N*d(M,a)-M*d(N,a)))
    v=lambda s:a*np.sum(M*con(flow(z,N,s,a,8),a)[0])/s
    s=.4*a; B=(4*v(s/2)-v(s)); B=(8*v(s/4)-6*v(s/2)+v(s))/3
    Om=np.block([[np.zeros((3*L,3*L)),np.eye(3*L)],[-np.eye(3*L),np.zeros((3*L,3*L))]])
    Dl=J@Om@J.T; sv=np.linalg.svd(Dl,compute_uv=False); rank=np.sum(sv>1e-9*sv[0])
    # best lapse: smallest singular direction, and fraction of nearly consistent ones
    print("L=%3d residual %.0e A=%.4e B=%.4e rank of bracket matrix %d of %d; largest %.2e median %.2e smallest %.2e"%(L,res,A,B,rank,2*L,sv[0],np.median(sv),sv[-1]),
      "" if old is None else " orders A %.2f B %.2f"%tuple(np.log(np.abs(np.array(old[:2])/[A,B]))/np.log(L/old[2]))); old=(A,B,L)
