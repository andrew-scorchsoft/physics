# scalar on a scalar-free background, hyperboloidal slices, quasinormal frequencies w (growth if Im w>0). coefficients of the static operator from their kc; my slicing, stencils and boundary treatment
import os,sys;sys.path.insert(0,'./code')
sys.argv=sys.argv[:1]+sys.argv[1:]
A_=sys.argv[1:];sys.argv=sys.argv[:1]
from op2d import *
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import scipy.sparse as sp, scipy.sparse.linalg as spl
def forn(x0,x):
    n=len(x);sc=np.abs(x-x0).max();V=np.vander((x-x0)/sc,n,increasing=True).T;I=np.eye(n);return np.linalg.solve(V,I[1])/sc,np.linalg.solve(V,2*I[2])/sc**2
def freq(f,De,rq,Lh=3.,sh=(.05j,.2+.05j,-.2+.05j,.6+.1j,-.6+.1j,1.5+.1j,-1.5+.1j),k=5,p=3,kill=0.,m=0):
    b=loadsol(f);g=b.g;g.De=De;g.q=De*rq;U=b.U
    o=Op(g,U,b.a);K,W=o.kc(m,'all');nm=[F[0] for F in basis(m,De)];r,i=nm.index('pr'),nm.index('pi');ny,nt=g.ny-2,g.nt-1
    R=o.R;c=[K[0][j,r,r] for j in range(6)];a1=K[1][0,r,i]*R;a2=K[2][0,r,r]*R*R
    h1=R*R/np.sqrt(R*R+Lh**2);h2=R**2*(R**2+2*Lh**2)/(R**2+Lh**2)**1.5
    y=np.log(np.where(g.R>0,g.R,1e-300));D1=np.zeros((ny,ny));D2=np.zeros((ny,ny))
    for q in range(ny):
        c0=q+1;lo,hi,w1,w2=g.st[c0]
        if hi>ny: hi=ny;lo=hi-2*p;w1,w2=forn(y[c0],y[lo:hi+1])
        for t,j in enumerate(range(lo,hi+1)):
            if j>=1: D1[q,j-1]=w1[t];D2[q,j-1]=w2[t]
    s=sp.csr_matrix;I=sp.eye(ny);J=sp.eye(nt);Z=s(g.Dz[1:,1:]);ZZ=s(g.Dzz[1:,1:]);d=[sp.kron(I,J),sp.kron(I,Z),sp.kron(s(D1),J),sp.kron(I,ZZ),sp.kron(s(D1),Z),sp.kron(s(D2),J)];dg=sp.diags
    M0=sum(dg(c[j])@d[j] for j in range(6));M1=dg(-a1+0j)+1j*(dg(h1*c[2])+dg(h1*c[4])@d[1]+dg(2*h1*c[5])@d[2]+dg(h2*c[5]));M2=dg(-a2-h1**2*c[5]+0j)
    n=ny*nt;B=sp.bmat([[sp.eye(n),None],[None,M2]]).tocsr();out=[]
    for s0 in sh:
        lu=spl.splu((M0+s0*M1+s0*s0*M2).tocsc())
        def mv(x):
            a,bb=x[:n],x[n:];u=-lu.solve(M2@bb+M1@a+s0*(M2@a));return np.concatenate([u,s0*u+a])
        w,V=eigs(LinearOperator((2*n,2*n),matvec=mv,dtype=complex),k=k,which='LM',tol=1e-8,v0=np.random.default_rng(0).normal(size=2*n)+0j)
        for l in s0+1/w:
            if not any(abs(l-q)<1e-5 for q in out): out.append(l)
    return b.a,g.R[1],g.R[-2],(ny,nt),sorted(out,key=lambda l:-l.imag)
if __name__=='__main__': exec(A_[0])
