# Hodge-de Rham spectrum on 2-forms, adjoint sector, Kahler-Einstein SU(3)/T^2 : is Termonia's 144-16 sqrt33 a basic primitive (1,1) mode?
import numpy as np, itertools as it
E=lambda i,j:np.eye(3)[:,[i]]@np.eye(3)[[j],:]
def pair(i,j): return [(E(i,j)-E(j,i)).astype(complex), 1j*(E(i,j)+E(j,i))]
B=[]; [B.extend(pair(*p)) for p in [(0,1),(1,2),(0,2)]]   # m
B+= [1j*np.diag([1,-1,0]), 1j*np.diag([1,1,-2])/np.sqrt(3)]
ip=lambda x,y:-np.trace(x@y).real/2
c=np.array([[[ip(B[k],B[a]@B[b]-B[b]@B[a]) for k in range(8)] for b in range(8)] for a in range(8)]) # [a,b]=c k
ad=np.array([c[a].T for a in range(8)])  # ad[a][k,b]
al=np.array([1,1,2.])                     # KE: g=1,1,2 (non-normalised)
s=np.repeat(np.sqrt(al),2)                # orthonormal coframe e=s*theta
idx={k:list(it.combinations(range(6),k)) for k in range(5)}; pos={k:{I:n for n,I in enumerate(idx[k])} for k in idx}
def wedge(I):
    if len(set(I))<len(I): return 0,None
    sg=1;I=list(I)
    for i in range(len(I)):
        for j in range(len(I)-1-i):
            if I[j]>I[j+1]: I[j],I[j+1]=I[j+1],I[j];sg=-sg
    return sg,tuple(I)
def dmat(k):
    D=np.zeros((8*len(idx[k+1]),8*len(idx[k])))
    for n,I in enumerate(idx[k]):
        for a in range(6):
            sg,J=wedge((a,)+I)
            if sg:
                D[np.ix_(8*pos[k+1][J]+np.arange(8),8*n+np.arange(8))]+=sg*ad[a]/s[a]
        for p,cc in enumerate(I):
            for a,b in it.combinations(range(6),2):
                v=-(-1)**p*c[a,b,cc]*s[cc]/(s[a]*s[b])
                if v:
                    sg,J=wedge(I[:p]+(a,b)+I[p+1:])
                    if sg:
                        D[np.ix_(8*pos[k+1][J]+np.arange(8),8*n+np.arange(8))]+=sg*v*np.eye(8)
    return D
def inv(k):
    M=[]
    for h in (6,7):
        T=np.zeros((8*len(idx[k]),)*2)
        for n,I in enumerate(idx[k]):
            T[8*n:8*n+8,8*n:8*n+8]+=ad[h]
            for p,cc in enumerate(I):
                for a in range(6):
                    v=-c[h,a,cc]
                    if v:
                        sg,J=wedge(I[:p]+(a,)+I[p+1:])
                        if sg: T[np.ix_(8*pos[k][J]+np.arange(8),8*n+np.arange(8))]+=sg*v*np.eye(8)
        M.append(T)
    u,w,vt=np.linalg.svd(np.vstack(M)); return vt[np.sum(w>1e-9):].T
P={k:inv(k) for k in (0,1,2,3)}
d={k:P[k+1].T@dmat(k)@P[k] for k in (0,1,2)}
print("d^2",np.abs(d[1]@d[0]).max(),np.abs(d[2]@d[1]).max(), "leak",max(np.abs(dmat(k)@P[k]-P[k+1]@d[k]).max() for k in d))
L0=np.linalg.eigvalsh(d[0].T@d[0]); L2=d[2].T@d[2]+d[1]@d[1].T
# complex structure J: J e_{2i}=eps_i e_{2i+1}
best=None
for eps in it.product((1,-1),repeat=3):
    J=np.zeros((6,6)); 
    for i in range(3): J[2*i+1,2*i]=eps[i];J[2*i,2*i+1]=-eps[i]
    w=np.zeros(8*15)
    # dJ=0 test on singlet
    dw=0; vec={}
    for i in range(3): vec[(2*i,2*i+1)]=eps[i]
    out={}
    for I,v in vec.items():
        for p,cc in enumerate(I):
            for a,b in it.combinations(range(6),2):
                q=-(-1)**p*c[a,b,cc]*s[cc]/(s[a]*s[b])*v
                sg,K=wedge(I[:p]+(a,b)+I[p+1:])
                if sg: out[K]=out.get(K,0)+sg*q
    if max(abs(x) for x in out.values())<1e-9: best=(eps,J)
eps,J=best; print("Kahler signs",eps)
c2=L0[0]/4 if False else None
A=np.zeros((15,15)); 
for n,(a,b) in enumerate(idx[2]):
    m=np.zeros((6,6));m[a,b]=1;m[b,a]=-1; m=J@m@J.T
    for q,(x,y) in enumerate(idx[2]): A[q,n]=m[x,y]
om=np.zeros(15)
for i in range(3): om[pos[2][(2*i,2*i+1)]]=eps[i]
P11=np.kron((np.eye(15)+A)/2,np.eye(8)); Tr=np.kron(om[None,:]/np.sqrt(3),np.eye(8))
# scale: adjoint scalar lowest eigenvalue = 2*(2c^2)=4c^2 on KE with isometries
c2=L0[0]/4; print("scalar adjoint eigs /c^2",L0/c2)
C=np.vstack([d[1].T,(np.eye(120)-P11)@P[2],Tr@P[2]])   # coclosed, (1,1), primitive
u,w,vt=np.linalg.svd(C); N=vt[np.sum(w>1e-9):].T
R=L2@N; print("closure",np.abs(R-N@(N.T@R)).max()); lam=np.linalg.eigvalsh(N.T@L2@N)/c2
print("primitive transverse (1,1), adjoint: lambda/c^2 =",lam); print("9-sqrt33 =",9-33**.5," Termonia (144-16 sqrt33)/16")
print("m^2L^2 =",[2*(x+2-np.sqrt(16*x+4)) for x in lam])
