"""Own Chevalley-Eilenberg implementation. N010 = SU(3)/U(1)_8 with Termonia's rescalings; flag = SU(3)/T^2 KE.
k-forms in rep V=8: (Lambda^k m* (x) V)^H. No use of any other code."""
import numpy as np, itertools
from scipy.linalg import null_space,eigh
np.set_printoptions(precision=8,suppress=True,linewidth=150)
l=np.zeros((8,3,3),complex)
l[0][0,1]=l[0][1,0]=1; l[1][0,1]=-1j;l[1][1,0]=1j; l[2]=np.diag([1,-1,0])
l[3][0,2]=l[3][2,0]=1; l[4][0,2]=-1j;l[4][2,0]=1j; l[5][1,2]=l[5][2,1]=1;l[6][1,2]=-1j;l[6][2,1]=1j
l[7]=np.diag([1,1,-2])/3**.5
T=1j*l/2
f=np.array([[[-2*np.trace((T[i]@T[j]-T[j]@T[i])@T[k]).real for j in range(8)] for i in range(8)] for k in range(8)])  # [Ti,Tj]=f[k,i,j]Tk
rho=np.array([f[:,i,:] for i in range(8)])
class Coset:
    def __init__(s,m,h,norm2):
        """m,h index lists; norm2[i]=|T_i|^2"""
        s.m,s.h=m,h;s.n=len(m);s.g=np.array([norm2[i] for i in m],float)
        s.B={};s.I={}
        for k in range(s.n+1):
            s.B[k]=list(itertools.combinations(range(s.n),k));s.I[k]={b:i for i,b in enumerate(s.B[k])}
        s.inv={k:null_space(np.vstack([s.L(k,T_) for T_ in h]),rcond=1e-10) for k in range(5)}
    def put(s,k,idx):
        if len(set(idx))<k: return None,0
        p=sorted(range(k),key=lambda i:idx[i]);sg=1
        for i in range(k):
            for j in range(i+1,k):
                if idx[i]>idx[j]: sg=-sg
        return s.I[k][tuple(sorted(idx))],sg
    def L(s,k,X):
        """Lie action of T_X (X in normaliser of h) on Lambda^k m* (x) V: (L w)(x..)=rho(X)w(x..)-sum w(..[X,x]_m..)"""
        N=len(s.B[k]);M=np.kron(np.eye(N),rho[X])
        for a,b in enumerate(s.B[k]):
            for q in range(k):
                for t in range(s.n):
                    c=f[s.m[t],X,s.m[b[q]]]
                    if abs(c)>1e-14:
                        i,sg=s.put(k,b[:q]+(t,)+b[q+1:])
                        if sg: M[8*a:8*a+8,8*i:8*i+8]-=sg*c*np.eye(8)
        return M
    def d(s,k):
        M=np.zeros((8*len(s.B[k+1]),8*len(s.B[k])))
        for a,b in enumerate(s.B[k+1]):
            for i in range(k+1):
                r=s.I[k][b[:i]+b[i+1:]]; M[8*a:8*a+8,8*r:8*r+8]+=(-1)**i*rho[s.m[b[i]]]
            for i in range(k+1):
                for j in range(i+1,k+1):
                    rest=b[:i]+b[i+1:j]+b[j+1:]
                    for t in range(s.n):
                        c=f[s.m[t],s.m[b[i]],s.m[b[j]]]
                        if abs(c)>1e-14:
                            r,sg=s.put(k,(t,)+rest)
                            if sg: M[8*a:8*a+8,8*r:8*r+8]+=(-1)**(i+j)*sg*c*np.eye(8)
        return M
    def G(s,k): return np.repeat([np.prod([1/s.g[i] for i in b]) if k else 1. for b in s.B[k]],8)
    def ops(s,k):
        """on invariant forms: returns basis P (orthonormal wrt G), dstar_d and d_dstar matrices"""
        P=s.inv[k]; GG=P.T@(s.G(k)[:,None]*P); w,U=np.linalg.eigh(GG); P=P@U/np.sqrt(w)
        D=s.d(k)@P; dd=D.T@(s.G(k+1)[:,None]*D)
        out=np.zeros_like(dd)
        if k>0:
            Pm=s.inv[k-1];Dm=s.d(k-1)@Pm; Gm=Pm.T@(s.G(k-1)[:,None]*Pm)
            X=P.T@(s.G(k)[:,None]*Dm); out=X@np.linalg.solve(Gm,X.T); 
        return P,dd,out
def ricci(m,h,norm2):
    n=len(m);g=np.array([norm2[i] for i in m],float); C=np.array([[[f[m[k],m[i],m[j]]*np.sqrt(g[k]/g[i]/g[j]) for j in range(n)] for i in range(n)] for k in range(n)])
    # Besse 7.38: Ric(X,X)=-1/2 sum|[X,Xi]_m|^2 -1/2 B(X,X)+1/4 sum <[Xi,Xj],X>^2 ; unimodular
    B=np.einsum('ikl,jlk->ij',rho,rho)
    R=-.5*np.einsum('kai,kbi->ab',C,C)+.25*np.einsum('aij,bij->ab',C,C)
    return R-.5*np.array([[B[m[a],m[b]]/np.sqrt(g[a]*g[b]) for b in range(n)] for a in range(n)])
if __name__=='__main__':
    print('gell-mann algebra ok',abs(np.einsum('kab->kab',np.array([rho[i]@rho[j]-rho[j]@rho[i]-np.einsum('k,kab->ab',f[:,i,j],rho) for i in range(8) for j in range(8)])).reshape(-1)).max()<1e-12)
    for nm,ra,rA in (('N=3 rescaling r_a=2, r_A=4sqrt2',2.,4*2**.5),('other Einstein r_a=10/3, r_A=4sqrt10/3',10/3,4*10**.5/3)):
        # coset gen T_a=i/2(l_a-s_a): i l_a/2 = (T_a+T_H)/2 -> |i l_a/2|=1/(2 r_a); |i l_A/2|=1/r_A
        N2={0:1/(2*ra)**2,1:1/(2*ra)**2,2:1/(2*ra)**2,**{i:1/rA**2 for i in (3,4,5,6)}}
        m7=[0,1,2,3,4,5,6]
        print('\n==',nm,'Ricci N010 (standard):',np.diag(ricci(m7,[7],N2)))
        m6=[0,1,3,4,5,6]
        print('  base flag Ricci:',np.diag(ricci(m6,[2,7],N2)))
        N=Coset(m7,[7],N2);Fl=Coset(m6,[2,7],N2)
        print('  d^2=0:',np.abs(N.d(2)@N.d(1)@N.inv[1]).max(),np.abs(Fl.d(2)@Fl.d(1)@Fl.inv[1]).max())
        w=np.linalg.eigvalsh(N.ops(0)[1]);print('  N010 functions in 8:',w)
        P,dd,ld=N.ops(2)
        # J Casimir of right SU(2) on invariant 2-forms
        Gm=N.G(2)[:,None]
        Js=[P.T@(Gm*(N.L(2,i)@P)) for i in range(3)]
        for J in Js: assert np.abs(J+J.T).max()<1e-9
        cas=-sum(J@J for J in Js); assert np.abs(cas@dd-dd@cas).max()<1e-8 and np.abs(Js[2]@dd-dd@Js[2]).max()<1e-8
        coc=null_space(ld,rcond=1e-9)                         # co-closed
        A=coc.T@dd@coc;c2=coc.T@cas@coc; J3=coc.T@(Js[2]@Js[2])@coc
        e,U=np.linalg.eigh(A+1e-3*c2-1e-6*J3)
        lst=[(round((u@A@u),7),round((-1+np.sqrt(1+4*u@c2@u))/2,4)) for u in U.T]
        from collections import Counter
        for (x,J),n in sorted(Counter(lst).items(),key=lambda t:(t[0][1],t[0][0])): print('   *d*d lambda=%.7f lambda/16=%.7f J=%.3f states %d (copies of 2J+1: %.2f)'%(x,x/16,J,n,n/(2*J+1)))
        print('   144-16sqrt33=',144-16*33**.5,'144+..',144+16*33**.5)
        # flag: primitive transverse (1,1) and pullback
        p,d6,l6=Fl.ops(2)
        # J form: j ~ curvature of the U(1)_3 connection: dx^3 restricted : (dx3)(Ti,Tj)=-f[3,i,j]
        J6=np.array([[-f[2,i,j] for j in m6] for i in m6]);s6=np.sqrt(Fl.g);Jo=J6/np.outer(s6,s6);Jo/=np.sqrt(-np.trace(Jo@Jo)/6)
        print('   J^2=-1 for curvature of the circle:',np.abs(Jo@Jo+np.eye(6)).max())
        def mat(v,B,s_):
            n=len(s_);M=np.zeros((n,n,8))
            for a,b in enumerate(B): M[b[0],b[1]]=v[8*a:8*a+8]/s_[b[0]]/s_[b[1]];M[b[1],b[0]]=-M[b[0],b[1]]
            return M
        cons=[]
        for q in range(p.shape[1]):
            M=mat(p[:,q],Fl.B[2],s6); tr=np.einsum('ij,ijv->v',Jo,M); I=np.einsum('ia,jb,ijv->abv',Jo,Jo,M)-M
            cons.append(np.concatenate([tr,I.ravel()]))
        K=null_space(np.vstack([np.array(cons).T,l6]),rcond=1e-9)
        e6,U6=np.linalg.eigh(K.T@d6@K);print('   flag primitive transverse (1,1) in 8: lambda',e6,' /16',e6/16)
        # pullback as cochain
        for q in range(len(e6)):
            v=p@K@U6[:,q];V=np.zeros(8*len(N.B[2]))
            for a,b in enumerate(Fl.B[2]):
                bb=tuple(sorted((m7.index(m6[b[0]]),m7.index(m6[b[1]]))));V[8*N.I[2][bb]:8*N.I[2][bb]+8]=v[8*a:8*a+8]
            y=P.T@(N.G(2)*V);n=y@y
            assert np.abs(P@y-V).max()<1e-9
            print('     pullback %.7f: coclosed res %.1e, eigen res %.1e, J=%.6f'%(e6[q],np.sqrt(y@ld@y/n),np.linalg.norm(dd@y-e6[q]*y)/n**.5,(-1+np.sqrt(1+4*(y@cas@y)/n))/2))
