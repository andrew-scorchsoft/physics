# Checks: 6d Z2 model (K_-1 = U + D4(-1)) and shifted Z2; also Z4: is there any unshifted 6d version?
from exact import *
rng=np.random.default_rng(0)
def null_pairs(V,want=1,N=3,cap=4):
    Gk=np.array(V.T.dot(Gf).dot(V).astype(int).tolist()); r=len(Gk)
    X_=np.array(list(itertools.product(range(-N,N+1),repeat=r)) if (2*N+1)**r<2e6 else rng.integers(-N,N+1,(400000,r)))
    q=np.einsum('ab,bc,ac->a',X_,Gk,X_); Z=X_[(q==0)&(np.abs(X_).sum(1)>0)]; Z=Z[np.argsort(np.abs(Z).sum(1))][:3000]
    P=Z@Gk@Z.T; out=[]
    for a,b in zip(*np.where(P==want)):
        out.append((Z[a],Z[b]))
        if len(out)>=cap: break
    return out
V=kernel_basis(np.array((Mi*Mi).tolist(),dtype=object)); pairs=null_pairs(V,N=2)
print('U pairs in K_-1:',len(pairs))
for n in range(32):
    ai,aj=sols[n][:10],sols[n][10:]; M=Model(ai,aj,'Z2'); g=M.m
    if n not in (0,20): continue
    for a,b in pairs[:3]:
        la,lb=V.dot(a.astype(object)),V.dot(b.astype(object)); ch=(str(g.s(la)),str(g.s(lb)))
        r=M.count([Bf.dot(la),Bf.dot(lb)]); print('Z2 lift',n,'phases on U',ch,'n_V5',r[0],'n_H at D4 point',r[1],'momenta',r[3]['raw'],
          ('6d: T=9 V=12 -> H-V+29T=',r[1]-12+261) if r[0]==22 else '')
# generic Z2 point: p orthogonal to whole of K has only p=0
    print('  generic',Model(ai,aj,'Z2').count([Bf.dot(V[:,a]) for a in range(6)])[:2])
Vi=kernel_basis(np.array(Mi.tolist(),dtype=object)); 
for want in (1,2):
    ps=null_pairs(Vi,want,N=6,cap=10**9); print('Z4: null pairs in K_i with product',want,':',len(ps))
