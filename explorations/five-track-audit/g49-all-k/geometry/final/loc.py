import numpy as np, itertools, sys
from math import factorial
def pack(B1,B2,I,J): return np.concatenate([B1.ravel(),B2.ravel(),I,J])
def unpack(z,k): return z[:k*k].reshape(k,k),z[k*k:2*k*k].reshape(k,k),z[2*k*k:2*k*k+k],z[2*k*k+k:]
def herm(k):
    out=[]
    for i in range(k):
        m=np.zeros((k,k),complex);m[i,i]=1;out.append(m)
        for j in range(i):
            m=np.zeros((k,k),complex);m[i,j]=m[j,i]=2**-.5;out.append(m)
            m=np.zeros((k,k),complex);m[i,j]=1j*2**-.5;m[j,i]=-1j*2**-.5;out.append(m)
    return out
def act(h,z,k):
    B1,B2,I,J=unpack(z,k); return pack(h@B1-B1@h,h@B2-B2@h,h@I,-J@h)
def jq(z,k):
    B1,B2,I,J=unpack(z,k); return pack(-B2.conj().T,B1.conj().T,-J.conj(),I.conj())
def mu(z,k,zeta):
    B1,B2,I,J=unpack(z,k); c=lambda a:a@a.conj().T-a.conj().T@a
    R=.5*(c(B1)+c(B2)+np.outer(I,I.conj())-np.outer(J.conj(),J))-zeta*np.eye(k)
    Cc=B1@B2-B2@B1+np.outer(I,J); return R,Cc
ip=lambda x,y:np.vdot(x,y).real
def structs(v,k): return [v,1j*v,jq(v,k),1j*jq(v,k)]
def solve(z,k,zeta):
    H=herm(k)
    for it in range(200):
        R,Cc=mu(z,k,zeta)
        H1=(Cc+Cc.conj().T)/2;H2=(Cc-Cc.conj().T)/2j
        r=np.array([np.trace(h@A).real for A in (R,H1,H2) for h in H])
        if np.abs(r).max()<1e-13:break
        n=len(z);D=np.zeros((len(r),2*n))
        # numerical linear derivative: mu quadratic -> exact by polarisation
        for a in range(2*n):
            e=np.zeros(n,complex);e[a%n]=1 if a<n else 1j
            Rp,Cp=mu(z+e,k,zeta);Rm,Cm=mu(z-e,k,zeta)
            dR=(Rp-Rm)/2;dC=(Cp-Cm)/2
            D[:,a]=[np.trace(h@A).real for A in (dR,(dC+dC.conj().T)/2,(dC-dC.conj().T)/2j) for h in H]
        s=np.linalg.lstsq(D,-r,rcond=None)[0]; st=s[:n]+1j*s[n:]
        z=z+st*min(1,2/np.linalg.norm(st))
    return z,np.abs(r).max()
def omega(x,y,k):
    a1,a2,I,J=unpack(x,k);b1,b2,K,M=unpack(y,k)
    return np.trace(a1@b2-a2@b1)+I@M-K@J
def setup(z,k):
    H=herm(k)
    LH=[1j*act(h,z,k) for h in H]
    L=np.array([[ip(a,b) for a in LH] for b in LH])
    # E = complex orthocomplement of span_C{l h, j l h} and traces
    cons=[v for a in LH for v in (a,jq(a,k))]
    t=np.zeros(len(z),complex);t[:k*k]=np.eye(k).ravel();cons.append(t)
    t=np.zeros(len(z),complex);t[k*k:2*k*k]=np.eye(k).ravel();cons.append(t)
    M=np.array(cons).conj(); u,s,vh=np.linalg.svd(M); rk=(s>1e-9).sum()
    E=[vh[i].conj() for i in range(rk,len(z))]
    # symplectic orthonormal frame
    fr=[];
    for v in E:
        for f in fr: v=v-f*np.vdot(f,v)
        nv=np.linalg.norm(v)
        if nv<1e-8:continue
        v=v/nv; fr+= [v,jq(v,k)]
    return H,L,fr
def dens(z,k):
    H,L,fr=setup(z,k);n=len(fr);assert n==2*(k-1),n
    Li=np.linalg.inv(L)
    K=np.array([[[omega(x,act(h,y,k),k) for y in fr] for x in fr] for h in H])
    assert np.abs(K-K.transpose(0,2,1)).max()<1e-9
    P=np.einsum('aij,ab,bkl->ijkl',K,Li,K); S=P+P.transpose(0,2,1,3)+P.transpose(0,3,2,1)
    perms=list(itertools.permutations(range(n)));sg=[round(np.linalg.det(np.eye(n)[list(p)])) for p in perms]
    tot=0
    for p,a in zip(perms,sg):
        for q,b in zip(perms,sg):
            T=np.array([S[i,p[i],q[i],:] for i in range(n)])
            tot+=a*b*np.linalg.det(T)
    fib=4.0**n*tot   # C=1 ; n copies: (4C)^n/n! * n!
    # Euler density by Gauss-O'Neill
    T=[v for f in fr for v in (f,1j*f)];N=len(T)
    Cc=np.array([[[ [ -ip(y,sv) for y in T] for x in T] for h in H for sv in [None]][0:0] ]) if False else None
    CC=np.zeros((4,len(H),N,N))
    for hi,h in enumerate(H):
        for xi,x in enumerate(T):
            g=1j*act(h,x,k)
            for c,sv in enumerate(structs(g,k)):
                for yi,y in enumerate(T): CC[c,hi,xi,yi]=-ip(y,sv)
    assert np.abs(CC[0]+CC[0].transpose(0,2,1)).max()<1e-9 and np.abs(CC[1:]-CC[1:].transpose(0,1,3,2)).max()<1e-9
    II=np.einsum('caxy,ab,cbzw->xyzw',CC[1:],Li,CC[1:]);A=np.einsum('axy,ab,bzw->xyzw',CC[0],Li,CC[0])
    # R(x,y,z,w), R(x,y,x,y)=sec
    R=np.einsum('xzyw->xyzw',II)-np.einsum('yzxw->xyzw',II)+2*A-np.einsum('yzxw->xyzw',A)-np.einsum('zxyw->xyzw',A)
    ric=np.einsum('xyxw->yw',R)
    # Pfaffian via bitmask algebra
    def mul(f,g):
        o={}
        for a,x in f.items():
            for b,y in g.items():
                if a&b:continue
                s=0
                for i in range(N):
                    if b>>i&1: s+=bin(a>>(i+1)).count('1')
                o[a|b]=o.get(a|b,0)+(-1)**s*x*y
        return o
    Om=[[{(1<<a)|(1<<b):R[a,b,c,d] for a in range(N) for b in range(a+1,N)} for d in range(N)] for c in range(N)]
    def pf(idx):
        if not idx:return {0:1.0}
        i=idx[0];o={}
        for m,j in enumerate(idx[1:]):
            rest=[x for x in idx[1:] if x!=j]
            for a,x in mul(Om[i][j],pf(rest)).items(): o[a]=o.get(a,0)+(-1)**m*x
        return o
    e=pf(list(range(N)))[(1<<N)-1]/(2*np.pi)**(N//2)
    return fib,e,np.abs(ric).max(),np.linalg.eigvalsh(L)
if __name__=='__main__':
    rng=np.random.default_rng(5)
    for k in (2,3):
        for t in range(3):
            z=(rng.normal(size=2*k*k+2*k)+1j*rng.normal(size=2*k*k+2*k))
            B1,B2,I,J=unpack(z,k)
            B1=B1-np.trace(B1)/k*np.eye(k);B2=B2-np.trace(B2)/k*np.eye(k)
            z,r=solve(pack(B1,B2,I,J),k,1.0)
            f,e,ric,ev=dens(z,k)
            print(k,'res',r,'ric',ric,'minL',ev[0],'fib/((16pi^2)^(k-1) e)=',f/((16*np.pi**2)**(k-1)*e),'e=',e)
