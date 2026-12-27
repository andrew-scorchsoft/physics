from thr import *
from scipy.linalg import eigh
from scipy.interpolate import make_interp_spline
from scipy.optimize import brentq
def inv(Dl,q2,n2):
    f=lambda x:nu2(Dl,q2,1/np.sqrt(x))-n2; xs=np.linspace(1e-3,8,8000); y=f(xs); k=np.nonzero(y[:-1]*y[1:]<0)[0]; return 1/np.sqrt(brentq(f,xs[k[0]],xs[k[0]+1])) if len(k) else np.nan
def run(f,at=None):
    P,u,a,q2,z=load(f); m2=P.Dl*(P.Dl-3); d=P.diag(u,q2); g=rings(P,u,q2); fl=flat(f); n=P.nR-1
    X,Y=P.X.reshape(P.nR,P.nc)[:n],P.Y.reshape(P.nR,P.nc)[:n]; G=[d[k][:n] for k in ('gss','gsw','gww')]; det=G[0]*G[2]-G[1]**2; N=-d['gtt'][:n]; A=np.abs(d['A'][:n]); E2=-d['F2'][:n]/2; phi=(d['phi'][:n]); sgn=np.sign(u[:n,:,6]); phi=np.abs(phi)*sgn
    def grad(F):
        q=np.zeros((P.nR,P.nc,7)); q[:n,:,0]=F; q[n,:,0]=2*F[-1]-F[-2]; j=P.jets(q)[:n,:,0]; return j[...,1],j[...,2]   # d/dX, d/dY
    def norm(F): gx,gy=grad(F); return np.sqrt((G[2]*gx**2-2*G[1]*gx*gy+G[0]*gy**2)/det)
    LA,LN=1/norm(np.log(A)),1/norm(.5*np.log(N)); hT=G[0]*Y**2-2*G[1]*X*Y+G[2]*X**2; hp=d['gpp'][:n]; w=P.wt/P.sg; sq=np.sqrt(hT*hp); i0=int(np.argmin(np.abs(np.log(g['lap'])-np.log(fl['lf'] if at is None else at))))
    out={}; 
    def eig(i,L,E02):
        mu=w*sq[i]; D=-P.sg[:,None]*P.Dc; K=D.T@((mu*L**2/hT[i])[:,None]*D)+np.diag(mu*(m2*L**2-q2*E02)); T=lg.legvander(P.c,min(16,P.nc-1)); l,v=eigh(T.T@K@T,T.T@(mu[:,None]*T)); y=T@v[:,0]; return l[0],y*np.sign(y.sum()),mu
    res=[]
    for i in range(max(8,i0-6),min(n-8,i0+7)) if at is None else [i0]:
        lA,y,mu=eig(i,LA[i],A[i]**2/N[i]*LA[i]**2); lB,yB,_=eig(i,LA[i],E2[i]*LA[i]**4); lN,_,_=eig(i,LN[i],E2[i]*LN[i]**4); res.append((i,lA,lB,lN))
    i=i0; lA,y,mu=eig(i,LA[i],A[i]**2/N[i]*LA[i]**2); lB,_,_=eig(i,LA[i],E2[i]*LA[i]**4); lN,_,_=eig(i,LN[i],E2[i]*LN[i]**4)
    W=mu*y; x=(np.log(A)@W)/W.sum(); ff=(phi@W)/W.sum(); j=slice(i-7,i+8); 
    sp=make_interp_spline(x[j],np.log(np.abs(ff[j])),k=5); s1,s2=sp(x[i],1),sp(x[i],2); lC=float(s2+s1**2+s1); av=lambda F:(F[i]*mu).sum()/mu.sum()
    U=m2*LA[i]**2-q2*A[i]**2/N[i]*LA[i]**2; print('   decomposition: nu2 with uniform profile %+.4f, eigen profile lowers it by %.4f; at pole/equator/pole local 1/4+U: %+.3f %+.3f %+.3f'%(.25+(U*mu).sum()/mu.sum(),(U*mu).sum()/mu.sum()-lA,.25+U[0],.25+U[P.nc//2],.25+U[-1]))
    n2=[.25+l for l in (lA,lB,lN,lC)]; r=[inv(P.Dl,q2,v) for v in n2]
    print('%-18s a %.4f nc%d lapse %.1e r_area %.4f nu2(area) %+.4f | nu2 A %+.4f B %+.4f Bn %+.4f C %+.4f | r_eff A %.4f B %.4f Bn %.4f C %.4f | r from E2 %.4f from L %.4f | E0 spread %.1e, Y spread %.2f L spread %.3f slope %.3f'%(f,a,P.nc,g['lap'][i],g['rA'][i],nu2(P.Dl,q2,g['rA'][i]),*n2,*r,1/np.sqrt(av(E2)-3),1/np.sqrt(1/av(LA**2)-6),np.ptp(np.sqrt(E2[i])*LA[i]**2)/(np.sqrt(E2[i])*LA[i]**2).mean(),np.ptp(y)/y.mean(),np.ptp(LA[i])/LA[i].mean(),s1),flush=True)
if __name__=='__main__':
    for f in sys.argv[1:]: run(f)
