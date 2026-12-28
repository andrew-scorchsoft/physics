# own code: round charged stars in global AdS4; full linear spherical pencil, NO assumption on rates
import numpy as np, sys
from scipy.linalg import eig
def cheb(N):
    k=np.arange(N); x=np.cos(np.pi*k/(N-1)); c=np.ones(N); c[0]=c[-1]=2; c*=(-1.)**k
    X=x[:,None]-x[None,:]; D=np.outer(c,1/c)/(X+np.eye(N)); D-=np.diag(D.sum(1)); 
    return (1-x)/2, -2*D   # y in [0,1]
class Sph:
    def __init__(s,N,De,q):
        s.N=N;s.De=De;s.q=q;s.m2=De*(De-3);s.y,s.D=cheb(N);s.w=1-s.y;s.s=s.y*(2-s.y);s.D2=s.D@s.D
    def parts(S,f,n,d):
        w,s,De=S.w,S.s,S.De
        g=1-s*w**3*n; G=np.exp(-d)*g; Gy=S.D@G
        f1=w*(S.D@f)-De*f; f2=w*w*(S.D2@f)-2*De*w*(S.D@f)+De*(De-1)*f
        return g,G,Gy,f1,f2
    def res(S,X,f0):
        N=S.N;f,n,d,e,A=X.reshape(5,N);w,s,De,q,D=S.w,S.s,S.De,S.q,S.D
        g,G,Gy,f1,f2=S.parts(f,n,d)
        cu=np.exp(-d)*(-w*De**2-s*w**2*n*(s*De**2-3*De))-s*De*Gy
        T=s*w*G*(S.D2@f)+(3*G-2*De*s*G+s*(w*Gy-G))*(D@f)+cu*f+q*q*A*A*f*w*np.exp(d)/g
        P2=w**(2*De+4)*(q*A*f*np.exp(d)/g)**2; PS=s*w**(2*De+2)*f1**2   # Pi^2, Psi^2 (Phi_y=w^(De-1) f1)
        # rho/w^4
        rho=s*w**0*w**0*e*e*w**0 # e_phys^2=r^2 w^6 eps^2 = s w^4 eps^2
        rho=rho+2*g*(P2+PS)*w**0/1*np.where(True,1,1)*0+2*g*(w**(2*De-2)*(q*A*f*np.exp(d)/g)**2+s*w**(2*De-4)*f1**2)+2*S.m2*w**(2*De-4)*f*f
        R=np.empty((5,N),dtype=X.dtype)
        R[0]=T; R[1]=3*w*n+s*(D@n)-rho
        R[2]=D@d+2*(w**(2*De+1)*(q*A*f*np.exp(d)/g)**2+s*w**(2*De-1)*f1**2)
        R[3]=3*w*e+s*(D@e)-2*q*q*A*f*f*np.exp(d)/g*w**(2*De-2)
        R[4]=D@A-np.exp(-d)*e
        R[2][-1]=d[-1]
        R[4][-1]=f[0]-f0
        return R.ravel()
    def solve(S,X,f0,tol=1e-10):
        for it in range(25):
            r=S.res(X,f0); n=len(X); J=np.empty((n,n))
            for j in range(n):
                Z=X.astype(complex);Z[j]+=1e-30j;J[:,j]=S.res(Z,f0).imag/1e-30
            dx=np.linalg.solve(J,-r);X=X+dx
            if np.abs(dx).max()<tol: return X
        raise RuntimeError('no conv %g'%np.abs(dx).max())
    def onset(S,eps):
        # vacuum n=d=e=0, A=De/q , f = eps*(1..): ground state is w^De exactly
        N=S.N;X=np.zeros((5,N));X[0]=eps;X[4]=S.De/S.q;return X.ravel()
    def pencil(S,X):
        N=S.N;f,n,d,e,A=X.reshape(5,N);w,s,De,q,D,D2=S.w,S.s,S.De,S.q,S.D,S.D2;I=np.eye(N);m2=S.m2
        g,G,Gy,f1,f2=S.parts(f,n,d);ed=np.exp(-d);dg=np.diag
        # Pi=w^(De+2)(iS0h + p+ i sg);  S0h=-q A f e^d/g
        S0=-q*A*f*np.exp(d)/g
        L1=dg(w)@D-De*I
        cu=ed*(-w*De**2-s*w**2*n*(s*De**2-3*De))-s*De*Gy
        TT=dg(s*w*G)@D2+dg(3*G-2*De*s*G+s*(w*Gy-G))@D+dg(cu)
        # unknown order u v p sg dn dd de dA
        Z=np.zeros((N,N));A_=[[Z.copy() for _ in range(8)] for _ in range(8)];B_=[[Z.copy() for _ in range(8)] for _ in range(8)]
        U,V,P,Q,DN,DD,DE_,DA=range(8)
        # delta(e^-d F)=ed*(-dd*F+dF), F=g/w^2, dF=-s w dn
        # eq1 /w^De: lam(u+iv)=G(p+i sg)+ i S0 *w^2*ed*(-dd g/w^2 - s w dn)+iqA(u+iv)+iq dA f
        B_[0][U]=I.copy();A_[0][P]=dg(G);A_[0][V]=-dg(q*A)
        B_[1][V]=I.copy();A_[1][Q]=dg(G);A_[1][U]=dg(q*A);A_[1][DA]=dg(q*f)
        A_[1][DD]=-dg(S0*G);A_[1][DN]=-dg(S0*ed*s*w**3)
        # eq2 / w^(De+1): w*lam*(p+i sg)= w iqA(p+i sg) - w q dA S0 + TT(u+iv) + dd q^2A^2 f w e^d/g - s G dd_y f1 + [3Hf1+sHf2+s(wH_y-2H)f1]
        B_[2][P]=dg(w);A_[2][Q]=-dg(w*q*A);A_[2][DA]=-dg(w*q*S0);A_[2][U]=TT
        A_[2][DD]=dg(q*q*A*A*f*w*np.exp(d)/g)-dg(s*G*f1)@D
        H=dg(-ed*s*w**2);A_[2][DN]=dg(3*f1+s*f2-2*s*f1)@H+dg(s*w*f1)@D@H
        B_[3][Q]=dg(w);A_[3][P]=dg(w*q*A);A_[3][V]=TT
        # eq3 d n
        A_[4][DN]=dg(3*w)+dg(s)@D
        A_[4][DE_]=-dg(2*s*e)
        A_[4][DN]=A_[4][DN]+dg(2*s*w**3*(w**(2*De-2)*S0**2+s*w**(2*De-4)*f1**2))
        A_[4][Q]=-dg(4*g*w**(2*De-2)*S0)
        A_[4][U]=-(dg(4*g*s*w**(2*De-4)*f1)@L1+dg(4*m2*w**(2*De-4)*f))
        # eq4
        A_[5][DD]=D.copy();A_[5][Q]=dg(4*w**(2*De+1)*S0);A_[5][U]=dg(4*s*w**(2*De-1)*f1)@L1
        for j in range(8):A_[5][j][-1]=0
        A_[5][DD][-1,-1]=1
        # eq5 : 3w de + s de_y = 2q(-u S0 - f sg) w^(2De-2)
        A_[6][DE_]=dg(3*w)+dg(s)@D;A_[6][U]=dg(2*q*S0*w**(2*De-2));A_[6][Q]=dg(2*q*f*w**(2*De-2))
        A_[7][DA]=D.copy();A_[7][DE_]=-dg(ed);A_[7][DD]=dg(ed*e)
        for j in range(8):A_[7][j][-1]=0
        A_[7][DA][-1,-1]=1
        return np.block(A_),np.block(B_)
    def rates(S,X,cut=12):
        A,B=S.pencil(X);N=S.N
        # eliminate constraints
        n=4*N;K=A[:n,:n]-A[:n,n:]@np.linalg.solve(A[n:,n:],A[n:,:n]);M=B[:n,:n]
        a,b=eig(K,M,right=False,homogeneous_eigvals=True)
        ok=np.abs(b)>1e-9*np.abs(a);l=a[ok]/b[ok];l=l[np.abs(l)<cut]
        return l[np.lexsort((l.imag,-l.real))]
if __name__=='__main__':
    De=int(sys.argv[1]);q=float(sys.argv[2]);N=int(sys.argv[3]);f=[float(x) for x in sys.argv[4].split(':')]
    S=Sph(N,De,q);fs=np.linspace(*f[:2],int(f[2]));X=S.onset(fs[0]);prev=None
    print('Delta',De,'q',q,'N',N,' f0  mu  Q  2M  lam(top 3)  max|both parts nonzero|')
    for f0 in fs:
        g=X if prev is None else 2*X-prev
        try: Y=S.solve(g,f0)
        except Exception as ex: print(f0,ex);break
        prev,X=X,Y;v=Y.reshape(5,N);l=S.rates(Y)
        off=np.minimum(abs(l.real),abs(l.imag));
        print('%.4f %.6f %.6f %.6f'%(f0,v[4][-1],v[3][-1],v[1][-1]),np.round(l[:3],5),'%.1e'%off.max(), 'lowest|im|',np.round(np.sort(abs(l.imag[l.imag>1e-6]))[:3],4),flush=True)
