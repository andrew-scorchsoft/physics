import numpy as np, itertools
from stab import *
rng=np.random.default_rng(1)
def rhs(M,n,mats):
    d=2**n; t=lambda A:(np.trace(A)).real
    def sym(A):
        A2=A@A; p1,p2,p3,p4=np.trace(A),np.trace(A2),np.trace(A2@A),np.trace(A2@A2)
        return (p1**4+6*p1**2*p2+3*p2**2+8*p1*p3+6*p4)/24
    b=24/(d*(d+1)*(d+2)*(d+4)); c=6/((d+1)*(d+2)*(d+4))
    return (b*sym(M)+c*sum(sym(P@M) for P in mats)/d**2).real
for n in (1,2,3):
    d=2**n; L=isotropic(n,n); mats=[mat(p,n) for p in range(4**n)]
    st=[]
    for S in L:
        for s in characters(S,n):
            A=proj(s,n); assert abs(np.trace(A)-1)<1e-9 and np.allclose(A@A,A)
            w,v=np.linalg.eigh(A); st.append(v[:,-1])
    st=np.array(st); print('n',n,'bases',len(L),'states',len(st))
    dev=0
    for _ in range(40):
        G=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); M=G+G.conj().T
        if _%2: v=rng.normal(size=d)+1j*rng.normal(size=d); M=np.outer(v,v.conj())
        l=np.mean(np.einsum('ij,jk,ik->i',st.conj(),M,st).real**4); dev=max(dev,abs(l/rhs(M,n,mats)-1))
    print('  fourth moment max rel deviation',dev)
    if n<=2: # full operator identity
        F=np.array([np.kron(np.kron(v,v),np.kron(v,v)) for v in st]); E4=F.T@F.conj()/len(st)
        D=d**4; Pi=np.zeros((D,D)); idx=np.array(list(itertools.product(range(d),repeat=4)))
        for pm in itertools.permutations(range(4)):
            j=np.ravel_multi_index(idx[:,pm].T,(d,)*4); Pi[j,np.arange(D)]+=1/24
        Q=sum(np.kron(np.kron(P,P),np.kron(P,P)) for P in mats)/d**2
        b=24/(d*(d+1)*(d+2)*(d+4)); c=6/((d+1)*(d+2)*(d+4))
        print('  operator identity error',abs(E4-b*Pi-c*Pi@Q).max(),'Q proj',abs(Q@Q-Q).max(),'comm',abs(Q@Pi-Pi@Q).max(),'trPiQ',np.trace(Pi@Q).real,(d+1)*(d+2)/6)
    # five sums on extreme-ish sign rules and random ones
    worst=np.zeros(6)
    for _ in range(60):
        # random or fixed-state sign rule
        phi=rng.normal(size=d)+1j*rng.normal(size=d); 
        if _%3==0: phi=np.eye(d)[0]
        ov=abs(st.conj()@phi)**2+1e-9*rng.random(len(st))
        if _%3==1: ov=rng.random(len(st))
        k=ov.reshape(len(L),d).argmax(1)+d*np.arange(len(L))
        rho=st[k].T@st[k].conj()/len(L); M=rho-np.eye(d)/d; mu=np.trace(M@M).real
        a=np.zeros(5)
        for P in mats:
            A=P@M;A2=A@A;m,t2,t3,t4=[np.trace(X).real for X in(A,A2,A2@A,A2@A2)]
            a+=[m**4,6*m*m*t2,3*t2*t2,8*m*t3,6*t4]
        B=np.array([d*mu/(d+1)**2,6*d*mu**2,3*d*mu/(d+1)**2,8*d*mu**2,6*d*mu**2])
        cub=mu**3*(d+1)*(d+2)*(d+4)/(14*mu+1/(d+1)**2)
        worst=np.maximum(worst,np.append(a/B,cub))
    print('  worst ratio of each of five sums to its bound, then cubic:',worst.round(3))
