"""Bosonic test: is the theta^4 component of a k=2 F-term in the span of (covariant vector field).(d S)?  Batch real arithmetic.
Fields per point: w[a,i,f], wb[a,f,i] (f=1..N flavours), v[a,l,i,j] (l=SU(2)_L), D[a,b,i,j] sym, X[I,i,j] with metric g_IJ."""
import numpy as np, itertools, sys
from eng import E4,ep,sgn
e=ep.astype(float)
prs=[(A,C) for A in range(4) for C in range(A+1,4)]
g6=np.zeros((6,6))
for (A,C,E,Q),s in E4:
    if A<C and E<Q: g6[prs.index((A,C)),prs.index((E,Q))]=s      # chi.chi := sum g6_IJ chi_I chi_J
def points(n,k,N,rng):
    r=lambda *s: rng.normal(size=(n,)+s)
    D=r(2,2,k,k); D=(D+np.swapaxes(D,1,2))/2
    return dict(w=r(2,k,N),wb=r(2,N,k),v=r(2,2,k,k),D=D,X=r(6,k,k))
def eom(p):
    """gradient of S0 = e e tr D D - e e (wb_a D_bd w_c + tr vb_a [D_bd, v_c]) + 1/2 e^{ab}(wb_a X.X w_b + tr vb_a [X,[X,v_b]]) - 1/4 tr[X,X]^2
    with v=v[:,0], vb=v[:,1]; returned as letters of the same type as the field they are dual to (index positions of the gradient)"""
    w,wb,v,D,X=(p[x] for x in('w','wb','v','D','X')); E={}
    ee=np.einsum
    V=v[:,:,0];B=v[:,:,1]
    # S pieces: sD= e^{ab}e^{cd} ...   D_bd matrix current: C_bd = -( w_c wb_a + [v_c, vb_a] ) e^{ab} e^{cd}
    def com(a,b): return a@b-b@a
    jj=ee('ncif,nafj->ncaij',w,wb)+ee('ncim,namj->ncaij',V,B)-ee('naim,ncmj->ncaij',B,V)
    cur=-ee('ab,cd,ncaij->nbdij',e,e,jj); cur=(cur+np.swapaxes(cur,1,2))/2
    dD=2*ee('ab,cd,nacij->nbdij',e,e,D)
    E['D']=dD+cur                                  # dS/dD_bd (transpose colour): dS = tr dD_bd E_bd
    XX=ee('IJ,nIij,nJjk->nik',g6,X,X)
    Dup=ee('ab,cd,nbdij->nacij',e,e,D)
    E['w']=-ee('nafj,nacji->ncfi',wb,Dup)+.5*ee('ab,nafj,nji->nbfi',e,wb,XX)        # dS = E_w[c,f,i] dw[c,i,f]
    E['wb']=-ee('nacij,ncjf->naif',Dup,w)+.5*ee('ab,nij,nbjf->naif',e,XX,w)
    L=lambda M: ee('IJ,nIij,nJajk->naik',g6,X,ee('nIij,najk->nIaik',X,M)-ee('naij,nIjk->nIaik',M,X))-ee('IJ,nJaij,nIjk->naik',g6,ee('nIij,najk->nIaik',X,M)-ee('naij,nIjk->nIaik',M,X),X)
    EB=-(ee('nacij,ncjk->naik',Dup,V)-ee('ncij,nacjk->naik',V,Dup))+.5*ee('ab,nbij->naij',e,L(V))   # dS=tr dB_a EB_a
    # dS/dV_c : -tr B_a [Dup_ac,dV_c] = -tr dV_c [B_a,Dup_ac]; X part symmetric
    EV=-(ee('naij,nacjk->ncik',B,Dup)-ee('nacij,najk->ncik',Dup,B))+.5*ee('ab,naij->nbij',e,L(B))
    E['v']=np.stack([EV,EB],2)
    # X
    jx=ee('ab,nbif,nafj->nij',e,w,wb)
    EX=.5*(ee('IJ,nJij,njk->nIik',g6,X,jx)+ee('IJ,nij,nJjk->nIik',g6,jx,X))
    # 1/2 e^{ab} tr B_a [X,[X,V_b]] g = -1/2 e g tr [X,B_a][X,V_b]; d/dX_I: -1/2 e g (tr dX [B_a,[X_J,V_b]] + tr dX [V_b,[X_J,B_a]])
    for a in(0,1):
        b=1-a
        for J in range(6):
            for I in range(6):
                if g6[I,J]:
                    EX[:,I]+=-.5*e[a,b]*g6[I,J]*(com(B[:,a],com(X[:,J],V[:,b]))+com(V[:,b],com(X[:,J],B[:,a])))
    # -1/4 g g tr [X_I,X_K][X_J,X_L]  -> gradient
    for I in range(6):
        for J in range(6):
            if g6[I,J]:
                for K in range(6):
                    for L_ in range(6):
                        if g6[K,L_]: EX[:,I]+=-.25*4*g6[I,J]*g6[K,L_]*com(X[:,K],com(X[:,J],X[:,L_]))
    E['X']=EX
    return E
def action(p):
    w,wb,v,D,X=(p[x] for x in('w','wb','v','D','X')); ee=np.einsum; V=v[:,:,0];B=v[:,:,1]
    jj=ee('ncif,nafj->ncaij',w,wb)+ee('ncim,namj->ncaij',V,B)-ee('naim,ncmj->ncaij',B,V)
    S=ee('ab,cd,nacij,nbdji->n',e,e,D,D)-ee('ab,cd,ncaij,nbdji->n',e,e,jj,D)
    XX=ee('IJ,nIij,nJjk->nik',g6,X,X); S=S+.5*ee('ab,nafi,nij,nbjf->n',e,wb,XX,w)
    c=lambda M: ee('nIij,najk->nIaik',X,M)-ee('naij,nIjk->nIaik',M,X)
    S=S-.5*ee('ab,IJ,nIaij,nJbji->n',e,g6,c(B),c(V))
    C=ee('nIij,nJjk->nIJik',X,X); C=C-np.swapaxes(C,1,2)
    return S-.25*ee('IJ,KL,nIKij,nJLji->n',g6,g6,C,C)
if __name__=="__main__":
    rng=np.random.default_rng(1)
    p=points(3,2,2,rng); E=eom(p); h=1e-4; d=points(3,2,2,rng)
    sh=lambda t:{n:p[n]+t*d[n] for n in p}
    num=(8*(action(sh(h))-action(sh(-h)))-(action(sh(2*h))-action(sh(-2*h))))/(12*h)
    ee=np.einsum
    an=ee('ncfi,ncif->n',E['w'],d['w'])+ee('naif,nafi->n',E['wb'],d['wb'])+ee('nalij,nalji->n',E['v'],d['v'])+ee('nabij,nabji->n',E['D'],d['D'])+ee('nIij,nIji->n',E['X'],d['X'])
    print(num,an); assert np.allclose(num,an,rtol=1e-6)
    # compare normalisation with crit.py action (mod-p fitted): done in t7
