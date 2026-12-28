# independent check of the zero mode: Rayleigh quotient from the metric fields with own quadrature and own expression for the energy form
from thc import *
def rayleigh(G,qf,D,x):
    q=x*D; ev,n2=lam(G,qf,D,q); nu=np.sqrt(max(n2,0)); QQ[0]=q*q; K,W=assemble(G,qf,D*(D-3.),cut=False,nu=nu)
    s=np.sort_complex(ev)[0].real+1e-7; lu=sl.lu_factor(K-s*W); v=np.random.default_rng(0).random(len(K))
    for i in range(12): v=sl.lu_solve(lu,W@v); v/=np.abs(v).max()
    v*=np.sign(v[np.abs(v).argmax()]); p=np.sqrt(1+6*G.R**2); off=0; num=den=grad=0; throat=0; mn=9
    for nm,e in G.els.items():
        g=v[off:off+e.n]; off+=e.n; r=e.ref; u=qf[nm]; n,t,H1,H2,H3,P=u.T
        mn=min(mn,g.min())
        if e.kind=='L': S=e.Y1; sh=S
        else:
            with np.errstate(all='ignore'): S=np.log(np.abs(1+r.Z**2)); sh=0*S
        # prefactor exponent and its derivs in physical coords, by definition
        ex=np.exp(np.minimum(-2*S,600)); le=r.la.a[0]+(1-2*nu)*p/4*np.log1p(ex)
        # gradient of ln prefactor: la derivs + chain
        if e.kind=='L': dS=(1.,0.)
        else:
            with np.errstate(all='ignore'): w=2*r.Z/(1+r.Z**2); dS=(w.real,-w.imag)
        c=-(1-2*nu)*p/2*ex/(1+ex); f1=(r.la.a[1]+c*dS[0])*g+e.D1@g; f2=(r.la.a[2]+c*dS[1])*g+e.D2@g
        det=H1*H3-H2**2
        lnN=r.nb.a[0]+p*sh+n; lnR=r.sb.a[0]+t; 
        with np.errstate(all='ignore'):
            pref=np.exp(2*le+lnN+lnR)*np.sqrt(det)
            gg=(H3*f1**2-2*H2*f1*f2+H1*f2**2)/det
            e2=r.e2c; A2=(r.Zf*P*np.exp(-n))**2
            # jacobian dY1dY2 = |det| dX dY
            X,Y=np.meshgrid(e.x,e.y,indexing='ij'); Dx,Dy=bary(e.x)[0],bary(e.y)[0]
            if nm[0]=='T': J=(e.Y2.max()-e.Y2.min())/2/(G.kap*(X.ravel()+1))
            elif nm[0]=='F': J=(e.Y2.max()-e.Y2.min())/2*2/(1-X.ravel())
            else:
                y1=e.Y1.reshape(e.nx,e.ny); y2=e.Y2.reshape(e.nx,e.ny); J=np.abs((Dx@y1)*(y2@Dy.T)-(y1@Dy.T)*(Dx@y2)).ravel()
            wt=np.outer(quadw(e.x),quadw(e.y)).ravel()*J
            a=wt*pref*(gg+D*(D-3)*e2*g*g); b=wt*pref*e2*A2*g*g
        a=np.nan_to_num(a,posinf=0,neginf=0); b=np.nan_to_num(b,posinf=0,neginf=0)
        num+=a.sum(); den+=b.sum(); 
        if nm[0]=='T': throat+=b.sum()
    return np.sqrt(num/den)/D,mn,throat/den,n2
if __name__=='__main__':
    for fn in sys.argv[2:]:
        G,qf,a,zh=load(fn); D=float(sys.argv[1]); x,fb,xb=xc(G,qf,D)
        if x is None: print(fn,'throat first'); continue
        R,mn,th,n2=rayleigh(G,qf,D,x); print(f'{fn} x_c={x:.7f} rayleigh x={R:.7f} min g={mn:.2e} weight in throat patch={th:.3f} x_BF={xb:.7f}',flush=True)
