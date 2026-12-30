"""Independent check B: the contact structures of arXiv:2311.00022's ancillary
notebook.  Its permutation rules (tr12...tr34) are re-typed below from the
notebook; its A_5,A_6,A_7 are contracted with 'p4a'=(e,p sin,0,p cos), e>0.
sign=-1 uses the all-incoming p_4 the rules need; sign=+1 is the notebook's choice.
Tests: (1) do the rules hold on the numbers?  (2) rank of the 201 symmetrised
structures; (3) is the bimetric quartic vertex inside each span?"""
import numpy as np, itertools, sys
rng=np.random.default_rng(3)
eta=np.diag([-1.,1,1,1]); PAIRS=[(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]
# state: dict of A1..A8 and Bij
def rule(ij,x):
    A=lambda n:x['A%d'%n]
    i,j=ij; sw={i:j,j:i}
    y={}
    for a,b in PAIRS:
        c,d=sorted((sw.get(a,a),sw.get(b,b))); y['B%d%d'%(a,b)]=x['B%d%d'%(c,d)]
    R={(1,2):[A(2),A(1),-A(3)-A(7),A(8),A(6),A(5),A(7),A(4)],
       (1,3):[-A(3)-A(7),-A(2)-A(6),-A(1)-A(5),-A(4)-A(8),A(7),A(6),A(5),A(8)],
       (1,4):[A(8),A(6),A(7),A(5),A(4),A(2),A(3),A(1)],
       (2,3):[-A(1)-A(5),A(3),A(2),A(4),A(5),A(7),A(6),-A(8)-A(4)],
       (2,4):[A(5),A(4),A(3),A(2),A(1),A(8),-A(7)-A(3),A(6)],
       (3,4):[A(1),A(2),A(4),A(3),-A(5)-A(1),-A(6)-A(2),-A(8)-A(4),-A(3)-A(7)]}[ij]
    for n in range(8): y['A%d'%(n+1)]=R[n]
    return y
def kin(s,t,m=1.):
    E=np.sqrt(s)/2;p=np.sqrt(E*E-m*m);th=np.arccos(1+t/(2*p*p)); ang=[0,np.pi,th,th-np.pi]
    P=[np.array([E,p*np.sin(a),0,p*np.cos(a)]) for a in ang]
    V=[]
    for a in ang:
        c,sn=np.cos(a),np.sin(a)
        V.append([1j/np.sqrt(2)/m*np.array([p,E*sn+g*1j*m*c,0,E*c-g*1j*m*sn]) for g in (1,-1)]+[np.array([0,0,1.,0])])
    return P,V
def nullvec(V,z): return V[0]+z*V[2]+z*z/2*V[1]    # e+.e- = -1, e0.e0=1
def values(P,e,sign):
    d=lambda a,b:np.einsum('...i,ij,...j->...',a,eta,b)
    p4=sign*P[3]
    x={'A1':d(e[0],P[1]),'A2':d(e[1],P[0]),'A3':d(e[2],P[0]),'A4':d(e[3],P[0]),
       'A5':d(e[0],p4),'A6':d(e[1],p4),'A7':d(e[2],p4),'A8':d(e[3],P[1])}
    for a,b in PAIRS: x['B%d%d'%(a,b)]=d(e[a-1],e[b-1])
    return x
AP={1:(1,5),2:(2,6),3:(3,7),4:(4,8)}
def monos():
    out=[]
    for ex in itertools.product(range(3),repeat=6):
        deg=[2]*4
        for q,(a,b) in zip(ex,PAIRS): deg[a-1]-=q;deg[b-1]-=q
        if min(deg)<0: continue
        for ks in itertools.product(*[range(g+1) for g in deg]): 
            out.append((ex,tuple((AP[i+1][0],k,AP[i+1][1],deg[i]-k) for i,k in enumerate(ks))))
    return out
def ev(M,x):
    r=1.
    for q,(a,b) in zip(M[0],PAIRS): r=r*x['B%d%d'%(a,b)]**q
    for a,k,b,l in M[1]: r=r*x['A%d'%a]**k*x['A%d'%b]**l
    return r
def structures(x):
    g=[x]+[rule(q,rule(p,x)) for p,q in [((1,2),(3,4)),((1,3),(2,4)),((1,4),(2,3))]]
    return np.array([sum(ev(M,y) for y in g) for M in MON])
MON=monos()
def rank(X):
    s=np.linalg.svd(X/np.maximum(np.linalg.norm(X,axis=1,keepdims=True),1e-300),compute_uv=False); r=int((s>s[0]*1e-9).sum())
    return r,s[r-1]/s[0],(s[r]/s[0] if r<len(s) else 0)
def onb(X):
    u,s,v=np.linalg.svd(X/np.maximum(np.linalg.norm(X,axis=1,keepdims=True),1e-300),full_matrices=False); return v[s>s[0]*1e-9]
if __name__=='__main__':
    s,t=9.3,-1.7
    P,V=kin(s,t); N=1000
    z=rng.normal(size=(4,N))+1j*rng.normal(size=(4,N)); z/=abs(z)**.5
    e=[np.array([nullvec(V[i],c) for c in z[i]]) for i in range(4)]
    gen={k:rng.normal(size=1500)+1j*rng.normal(size=1500) for k in ['A%d'%n for n in range(1,9)]+['B%d%d'%q for q in PAIRS]}
    print(len(MON),'monomials; formal symmetrised structures (free A,B):',rank(structures(gen))[0])
    ON={}
    for sg in (-1,1):
        x=values(P,e,sg); d=lambda a,b:np.einsum('...i,ij,j->...',a,eta,b)
        lhs=d(e[2],P[1]); bad=np.max(abs(lhs-(-x['A3']-x['A7'])))
        X=structures(x); ON[sg]=onb(X)
        print('incoming p4' if sg<0 else 'notebook p4a','| rule e3.p2 = -A3-A7 violated by',f'{bad:.2e}','| rank, last kept, first dropped:',rank(X))
    u=rank(np.vstack([ON[-1],ON[1]]))[0]
    print('dim(true n notebook) =',len(ON[-1])+len(ON[1])-u,'of',len(ON[-1]))
    np.savez(sys.argv[1] if len(sys.argv)>1 else '/dev/null',z=z)
    # bimetric quartic vertex (contact diagram of the action) on the same samples
    import refA_bigravity as bg
    T=bg.Theory(0.,1.)
    mm=np.sqrt(float(T.m2)); L=np.longdouble
    Pl=np.array(P)*np.array([[1],[1],[-1],[-1]])*mm; Pl=Pl*np.array([-1,1,1,1]); Pl=Pl.astype(L)
    mom=np.zeros((16,4),L)
    for S in range(1,15): mom[S]=sum(Pl[n] for n in range(4) if S>>n&1)
    F=np.zeros((16,N,4,4),bg.C)
    for n in range(4):
        q=e[n]*np.array([-1,1,1,1]); F[1<<n]=q[:,:,None]*q[:,None,:]
    V4=T.L(np.zeros_like(F),F,mom)[15].astype(complex)
    for sg,name in ((-1,'true span'),(1,'notebook span')):
        Q=ON[sg]; r=V4-(V4@Q.conj().T)@Q
        print('bimetric quartic vertex outside',name,': relative residual',f'{np.linalg.norm(r)/np.linalg.norm(V4):.2e}')
