import sys;sys.path.insert(0,'code')
from rows import *
def ampy(X,hs,order,N,seed,V1,k1,photon2,yv,first=0,pics=None,pos=None,chi=None):
    """as rows.amp with photon 2 held at y=i T yv (v in (0,1)); no y Jacobian; time lines integrated"""
    n=len(order);T=X/2/np.pi;rng=np.random.default_rng(seed)
    pics=pics or ''.join('-+'[(i+first)%2] for i in range(n));pos=place(n,first) if pos is None else pos
    x=lattice(n,N,rng);z1=np.asarray(0j);w=np.full(N,1/N);y=np.asarray(1j*T*yv);tb=np.asarray((y+1j*T)/2+.031)
    ops=[(B,tb),(V1,z1),(photon2,y)]
    for (c,j),p,q,t in zip(order,pics,pos,x.T):
        u=lam(*L8[j]) if c=='l' else theta(*TH[j]);ops.append((raiseR(u) if p=='+' else u,q+1j*T*t))
    geo=({},{},{});out=[];nt=sum(c=='t' for c,_ in order)
    for h in hs:
        cy=Cyl(X,h,[(k1,z1),(k2,y)],chi=chi_of(h) if chi is None else chi)
        f=corr(cy,ops,.123+.05j,per=True,geo=geo)
        out.append(sum(s*np.sum(g*w) for s,g in zip(cy.sg,f)))
    return np.array(out)*parity([j+10*(c=='l') for c,j in order])*(2*T)**n/(2*np.pi)**nt
def bot_y(X,hs,lo,N,yv,seed=1,S=2.,a=0.):return ampy(X,hs,ls(lo),N,seed,ph0(B1,k1of(S),1),k1of(S),V2(a),yv)
def one_y(X,hs,lo,N,yv,seed=1,S=2.,a=0.):return np.mean([ampy(X,hs,o,N,seed,GA1,k1of(S),V2(a),yv,first=1) for o in lr([('t',0)],ls(lo))],axis=0)/K1
def four_y(X,hs,lo,N,yv,seed=1,S=2.,a=0.):return np.mean([ampy(X,hs,o,N,seed,ph0(T1,k1of(S),1),k1of(S),V2(a),yv) for o in lr([('t',i) for i in range(4)],ls(lo))],axis=0)/(-1j*(S/(AL*KB))**2)
def tt_y(X,hs,lo,N,yv,seed=1,S=2.):return np.mean([ampy(X,hs,o,N,seed,GA1,k1of(S),raiseK(GA3,k2),yv) for o in lr([('t',0),('t',4)],ls(lo))],axis=0)/(-1j)
