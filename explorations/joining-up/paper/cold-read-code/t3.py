import numpy as np
rng=np.random.default_rng(2)
n=3;a=np.diag(np.sqrt(np.arange(1,n)),1).astype(complex);I=np.eye(n)
b1=np.kron(a,I);b2=np.kron(I,a);dg=lambda x:x.conj().T
def make():
    # local real fields: G_ij(P) for raising, G_ij(-P) for lowering; G12(P)=N+iQ, G12(-P)=N*+iQ*
    while True:
        s=rng.choice([.3,1,2]);
        Nn,Q,h=[s*(rng.normal()+1j*rng.normal())*rng.choice([.1,1]) for _ in range(3)]
        u1,u2,d1,d2=rng.exponential(1,4)
        Gu=np.array([[u1,Nn+1j*Q],[np.conj(Nn+1j*Q),u2]])
        x=np.conj(Nn)+1j*np.conj(Q);Gd=np.array([[d1,x],[np.conj(x),d2]])
        if np.linalg.eigvalsh(Gu)[0]>=0 and np.linalg.eigvalsh(Gd)[0]>=0: return Gu,Gd,Nn,Q,h
def gen(Gu,Gd,Nn,h):
    # raising op for species i at P: b_i^dagger, lowering b_i
    Ku=[dg(b1),dg(b2)];Kd=[b1,b2]
    # h real kernel: H = h(P) b1^dag... ; lowering1 raising2 coefficient conj(h)
    H=np.conj(h)*b1@dg(b2);H=H+dg(H)
    def L(r):
        o=-1j*(H@r-r@H)
        for G,K in((Gu,Ku),(Gd,Kd)):
            for i in range(2):
                for j in range(2):
                    M=dg(K[j])@K[i]
                    o=o+G[i,j]*(K[i]@r@dg(K[j])-.5*(M@r+r@M))
        return o
    return L
def pt(r): return r.reshape(n,n,n,n).transpose(0,3,2,1).reshape(n*n,n*n)
def mineig(L,va,vb):
    v=np.kron(va,vb);w=np.kron(va,vb.conj());X=pt(L(np.outer(v,v.conj())))
    # first order: compress to orthogonal complement of w
    Pj=np.eye(n*n)-np.outer(w,w.conj());return np.linalg.eigvalsh(Pj@X@Pj)[0]
bad=0;npt=0;tot=0;mx=0;mx8=9
e=np.eye(n)
for t in range(40000):
    Gu,Gd,Nn,Q,h=make();L=gen(Gu,Gd,Nn,h)
    u1,u2,d1,d2=Gu[0,0].real,Gu[1,1].real,Gd[0,0].real,Gd[1,1].real
    # both sign choices for which the response is h+q or h-q; determine from dynamics on coherent coherence
    ok=mineig(L,e[1],e[0])>-1e-10 and mineig(L,e[0],e[1])>-1e-10 and mineig(L,e[0],e[0])>-1e-10
    if not ok: npt+=1;continue
    tot+=1
    # pull coefficient: d<b2>/dt from <b1>: Heisenberg
    va=(e[0]+1e-4*e[1])/np.sqrt(1+1e-8);r=np.kron(np.outer(va,va),np.outer(e[0],e[0]))
    F=abs(np.trace(b2@L(r)))/1e-4
    x=F/(np.sqrt(u2)*(np.sqrt(d1)+np.sqrt(u1)));mx=max(mx,x);bad+=x>1+1e-3
    if t%100==0: assert min(abs(F-abs(h+Q)),abs(F-abs(h-Q)))<1e-2,(F,h,Q)
    D=(d1-u1)/2;mx8=min(mx8,u1+u2-np.sqrt(D*D+F*F)+D)
print('Lemma3: PPT-passing',tot,'NPT',npt,'violations of (7)',bad,'max ratio',mx,'min margin (8)',mx8)
