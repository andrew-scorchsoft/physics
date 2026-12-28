# hovering extremal black hole: spherical coordinates about the hole, reference = extremal RN-AdS spatial slice, g_tt=-f/(1+R^2)*N0^2, N0=sqrt(1+R^2)-R cos(beta)=1/Z
# units: reference hole at Poincare height 1; boundary r'=cot(beta/2); mu'(r')=z0 a (1+z0^2 r'^2)^(-n/2)
from fd2 import *; import sympy as sp, pickle, sys, functools
@functools.lru_cache(None)
def prefs():
    y,C,rh,ep,sg,De=sp.symbols('y C rh ep sg De',positive=True)
    R=rh+sg*y/(1-y); f=(R-rh)**2*(R**2+2*rh*R+3*rh**2+1)/R**2; c=((1+C)-ep**2*(1-C))/((1+C)+ep**2*(1-C)); omc=2*ep**2*(1-C)/((1+C)+ep**2*(1-C)); opc=2*(1+C)/((1+C)+ep**2*(1-C)); s2=omc*opc
    N0=(1+R**2*s2)/(sp.sqrt(1+R**2)+R*c); Rp=sp.diff(R,y); cp=sp.diff(c,C)
    P=[-f*N0**2/(1+R**2),Rp**2/f,R**2*cp**2/s2,Rp/sp.sqrt(f)*R*cp,R**2*s2,y,(1+R**2)**(-(De-1)/2)]
    out=[]
    for p in P: out.append([p,sp.diff(p,y),sp.diff(p,C),sp.diff(p,y,2),sp.diff(p,y,C),sp.diff(p,C,2)])
    return sp.lambdify((y,C,rh,ep,sg,De),out,'numpy',cse=True)
MP={(0,0):0,(1,1):1,(2,2):2,(1,2):3,(3,3):4}
def eqsG(P,v,q,De,ref=None):
    """P[f][k] prefactor jets; v (6,nf,M): f,f_y,f_C,f_yy,f_yC,f_CC (coordinates t,y,C,phi). residual normalised by the prefactor"""
    M=v.shape[2]; ty=v.dtype
    def jet(p,F):
        val=p[0]*F[0]; d1=np.zeros((4,M),ty); d2=np.zeros((4,4,M),ty)
        d1[1]=p[1]*F[0]+p[0]*F[1]; d1[2]=p[2]*F[0]+p[0]*F[2]
        d2[1,1]=p[3]*F[0]+2*p[1]*F[1]+p[0]*F[3]; d2[2,2]=p[5]*F[0]+2*p[2]*F[2]+p[0]*F[5]; d2[1,2]=d2[2,1]=p[4]*F[0]+p[1]*F[2]+p[2]*F[1]+p[0]*F[4]; return val,d1,d2
    def met(vf):
        g=np.zeros((4,4,M),ty);dg=np.zeros((4,4,4,M),ty);dd=np.zeros((4,4,4,4,M),ty)
        for (a,b),f in MP.items():
            V,D1,D2=jet(P[f],vf[:,f])
            for (i,j) in {(a,b),(b,a)}: g[i,j]=V;dg[i,j]=D1;dd[i,j]=D2
        return g,dg,dd
    def geom(g,dg,dd):
        gi=np.zeros_like(g); det=g[1,1]*g[2,2]-g[1,2]**2
        gi[0,0]=1/g[0,0];gi[3,3]=1/g[3,3];gi[1,1]=g[2,2]/det;gi[2,2]=g[1,1]/det;gi[1,2]=gi[2,1]=-g[1,2]/det
        L=.5*(np.einsum('dbc...->dbc...',dg)+np.einsum('dcb...->dbc...',dg)-np.einsum('bcd...->dbc...',dg)); G=np.einsum('ad...,dbc...->abc...',gi,L)
        dL=.5*(np.einsum('dbce...->dbce...',dd)+np.einsum('dcbe...->dbce...',dd)-np.einsum('bcde...->dbce...',dd)); dgi=-np.einsum('ap...,pqe...,qd...->ade...',gi,dg,gi)
        dG=np.einsum('ade...,dbc...->abce...',dgi,L)+np.einsum('ad...,dbce...->abce...',gi,dL); return gi,G,dG,dgi
    g,dg,dd=met(v); gi,G,dG,dgi=geom(g,dg,dd)
    if ref is None:
        w=np.zeros((6,nf,M)); w[0,[0,1,2,4]]=1; gb,dgb,ddb=met(w); _,Gb,dGb,_=geom(gb.real,dgb.real,ddb.real); ref=(Gb,dGb)
    Gb,dGb=ref
    Ric=np.einsum('abda...->bd...',dG)-np.einsum('abad...->bd...',dG)+np.einsum('aae...,ebd...->bd...',G,G)-np.einsum('ade...,eba...->bd...',G,G)
    X=G-Gb; xi=np.einsum('cd...,acd...->a...',gi,X); dxi=np.einsum('cde...,acd...->ae...',dgi,X)+np.einsum('cd...,acde...->ae...',gi,dG-dGb)
    Lie=.5*(np.einsum('c...,abc...->ab...',xi,dg)+np.einsum('cb...,ca...->ab...',g,dxi)+np.einsum('ac...,cb...->ab...',g,dxi))
    At,dA,ddA=jet(P[5],v[:,5]); Ph,dP,ddP=jet(P[6],v[:,6]); F=np.zeros((4,4,M),ty); F[1,0]=dA[1];F[0,1]=-dA[1];F[2,0]=dA[2];F[0,2]=-dA[2]
    FF=np.einsum('ac...,bd...,cd...->ab...',F,F,gi); F2=np.einsum('ab...,ab...->...',FF,gi); m2=De*(De-3)
    S=2*(FF-g*F2/4)+4*np.einsum('a...,b...->ab...',dP,dP)+2*m2*g*Ph**2; S[0,0]+=4*q*q*At**2*Ph**2; E=Ric+3*g-Lie-S
    mx=np.einsum('ca...,ca...->...',gi,ddA)-np.einsum('ca...,eca...,e...->...',gi,G,dA)-np.einsum('ca...,ec...,ae...->...',gi,G[:,:,0],F)-2*q*q*At*Ph**2
    kg=np.einsum('ca...,ca...->...',gi,ddP)-np.einsum('ca...,eca...,e...->...',gi,G,dP)-(m2+q*q*At**2*gi[0,0])*Ph
    out=np.array([E[0,0]/P[0][0],E[1,1]/P[1][0],E[2,2]/P[2][0],E[1,2]/P[3][0],E[3,3]/P[4][0],mx/P[5][0],kg/P[6][0]])
    return out,dict(xi2=np.einsum('a...,ab...,b...->...',xi,g,xi),G=G,dG=dG,g=g,gi=gi,ref=ref,F2=F2)
class HB(G2):
    """columns: C Gauss nodes; rows: y from eps0 to 1"""
    def __init__(s,nt,y,De,q,rh,z0,ep=.2,sg=.7,n=8.):
        s.nt,s.ny,s.De,s.q,s.rh,s.z0,s.ep,s.sg,s.n_=nt,len(y),De,q,rh,z0,ep,sg,n; s.y=y; s.n=s.ny*nt*nf; s.shape=(s.ny,nt,nf)
        s.C=np.cos(np.pi*(np.arange(nt)+.5)/nt); s.DC=lag(s.C); s.DCC=s.DC@s.DC
        s.Dz,s.Dzz=s.DC,s.DCC; s.st=[]; h=s.hw
        for i in range(s.ny):
            lo,hi=max(0,i-h),min(s.ny-1,i+h); c=fornberg(y[i],y[lo:hi+1],2); s.st.append((lo,hi,c[:,1],c[:,2]))
        s.w0=fornberg(y[0],y[:5],1)[:,1]
        Y,CC=np.meshgrid(y[1:-1],s.C,indexing='ij'); s.P=[[np.broadcast_to(np.asarray(k,float),Y.size).copy() for k in f] for f in prefs()(Y.ravel(),CC.ravel(),rh,ep,sg,De)]
        t=ep**2*(1-s.C)/(1+s.C); s.c=(1-t)/(1+t); s.rb=np.sqrt(1/t); s.mub=z0*(1+z0**2*s.rb**2)**(-n/2); s.R=rh+sg*y[:-1]/(1-y[:-1]); s.ref=None
        s.dl=0.; s.R0=0.
    def ads(s): U=np.zeros(s.shape); U[...,[0,1,2,4]]=1; return U
    def dbc(s,a): T=s.ads(); T[-1,:,5]=a*s.mub; return T
    def jets2(s,U):
        U1,U2=s.ds(U); Z=lambda M,F:np.einsum('ij,kjf->kif',M,F); return np.array([U,U1,Z(s.DC,U),U2,Z(s.DC,U1),Z(s.DCC,U)])
    def F(s,U,a,jac=False):
        J=s.jets2(U); v=np.moveaxis(J[:,1:-1],3,1).reshape(6,nf,-1); F0,d=eqsG(s.P,v,s.q,s.De,s.ref); s.ref=d['ref']
        R=np.zeros(s.shape); R[1:-1]=np.moveaxis(F0.reshape(nf,s.ny-2,s.nt),0,2)-(s.dl*s.R0[1:-1] if np.ndim(s.R0) else 0.); R[-1]=(U-s.dbc(a))[-1]; R[0]=np.tensordot(s.w0,U[:5],1)
        if not jac: return R,d
        M=v.shape[2]; c=np.zeros((6,nf,nf,M)); h=1e-30; gi=d['gi']; pn=[-.5]*5+[1.,1.]
        for e in range(nf): c[3,e,e]=pn[e]*gi[1,1]; c[5,e,e]=pn[e]*gi[2,2]; c[4,e,e]=2*pn[e]*gi[1,2]
        CH=300
        for b in range(0,M,CH):
            sl=slice(b,b+CH); vc=v[:,:,sl].astype(complex); Ps=[[k[sl] for k in f] for f in s.P]; rf=(s.ref[0][...,sl],s.ref[1][...,sl])
            for k in range(3):
                for f in range(nf): vc[k,f]+=1j*h; c[k,:,f,sl]=eqsG(Ps,vc,s.q,s.De,rf)[0].imag/h; vc[k,f]-=1j*h
        return R,d,c.reshape(6,nf,nf,s.ny-2,s.nt)
    def rowblocks(s,c,i):
        nb=s.nt*nf; nt=s.nt; I1=np.eye(nt)
        if i==s.ny-1: return [(i,np.eye(nb))]
        if i==0: return [(j,s.w0[j]*np.eye(nb)) for j in range(5)]
        lo,hi,c1,c2=s.st[i]; C=c[:,:,:,i-1]
        A_1=C[1][:,:,:,None]*I1+C[4][:,:,:,None]*s.DC; A_2=C[3][:,:,:,None]*I1; A_0=C[0][:,:,:,None]*I1+C[2][:,:,:,None]*s.DC+C[5][:,:,:,None]*s.DCC; out=[]
        for b in range(lo,hi+1):
            B=c1[b-lo]*A_1+c2[b-lo]*A_2
            if b==i: B=B+A_0
            out.append((b,np.transpose(B,(2,0,3,1)).reshape(nb,nb)))
        return out
    def lin(s,U,a,rhs=()):
        R,d,c=s.F(U,a,True); Fa=np.zeros(s.shape); Fa[-1,:,5]=-s.mub
        B=np.stack([-R.ravel(),-Fa.ravel()]+list(rhs),1); X=s.btsolve(c,B); return R,[X[:,k].reshape(s.shape) for k in range(X.shape[1])]
    def pole(s,U,which):  # value at C=+1 or -1 by extrapolation
        w=np.array([1/np.prod(2*(s.C[i]-np.delete(s.C,i))) for i in range(s.nt)]); L=w/(which-s.C); L/=L.sum(); return np.einsum('ijf,j->if',U,L)
    def info(s,U,a):
        _,d=s.F(U,a); K=kret(d).reshape(s.ny-2,s.nt); H=U[0]; x=d['xi2']
        rhS=s.rh*np.sqrt(H[:,4].mean()); return dict(a=a,xi2=np.abs(x).max(),Kmax=K.max(),KH=K[0].mean(),rh=rhS,H=[(H[:,f].min(),H[:,f].max()) for f in (0,1,2,4,5)],Phi=np.abs(U[...,6]).max())
def ygr(ny,e0=2e-3,s0=.03,s1=.05,mid=1.5):
    Y=np.r_[np.geomspace(e0,.1,4000)[:-1],np.linspace(.1,1,8000)]; d=1/(Y+s0)+1/(1-Y+s1)+mid; c=np.r_[0,np.cumsum((d[1:]+d[:-1])/2*np.diff(Y))]; c/=c[-1]
    from scipy.interpolate import CubicSpline; y=CubicSpline(c,Y)(np.linspace(0,1,ny)); y[0]=e0; y[-1]=1; return y
def KRN(r): # Kretschmann at extremal RN-AdS horizon
    L2=r*r/(1+6*r*r); return 4/L2**2+4/r**4   # AdS2(L2) x S2(r): R_abcd^2 = 4/L2^4+4/r^4 with L2 the squared radius
if __name__=='__main__':
    # Jacobian and symmetry checks: reference metric with n=0-like data
    rng=np.random.default_rng(0); g=HB(9,ygr(15),6,6.,.5,1.8); U=g.ads()+.05*rng.random(g.shape); U[...,5]+=.7; U[...,6]+=.2
    R,d,c=g.F(U,1.,True); X=rng.random(g.shape); e=1e-6; JX=(g.F(U+e*X,1.)[0]-g.F(U-e*X,1.)[0])/2/e; nb=g.nt*nf; Y=np.zeros(g.n)
    for i in range(g.ny):
        for j,B in g.rowblocks(c,i): Y[i*nb:i*nb+nb]+=B@X.ravel()[j*nb:j*nb+nb]
    s=np.abs(Y).reshape(g.shape).max((1,2)); print('jac rel',(np.abs(Y-JX.ravel()).reshape(g.shape).max((1,2))/s).max())
