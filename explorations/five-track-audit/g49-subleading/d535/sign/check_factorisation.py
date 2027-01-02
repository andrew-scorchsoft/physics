"""Signed factorisation of literal disk forms, measured in a theory where every sign is independently known:
colour-ordered Parke-Taylor currents j (h=1), opens cj, closeds c cbar j jbar.
Omega_n -> s * {.. phi_r}(-b0/L0){phi_s ..}: with the MSV propagator (their eq. after A.11, node in the FIRST open slot
of each bracket, coefficient extracted from the left) s = eps_n/(eps_n1 eps_n2) must be one universal sign.
Nothing about D3/D(-1), T2 or the two rows enters here."""
from rowdefs import *
m.mp.dps=40
class PT:
    def __init__(s,ring): s.ring=ring
    def __call__(s,seq):
        p={f[3]:f[1] for f in seq}; v=m.mpf(1); r=s.ring
        if set(p)!=set(r): return 0,None
        for a,b in zip(r,r[1:]+r[:1]): v/=(p[a]-p[b])
        return v,1
import engine; engine.MQ.pop('j',None)
Vj=lambda x,v,t:times(c_(x,v),fld('j',x,0,t))
Vc=lambda z,zb,v,vb,t:times(c_(z,v),c_(zb,vb),fld('j',z,0,t),fld('j',zb,0,t+'b'))
def Fj(x,v,t): return times(c_(x,v),[(1,[('c',x,1)])],fld('j',x,0,t))
# <phi_r| b0 |phi^s> for phi=kap c dc j, normalised by <phi~ phi>=1 ; b0 c dc j = - c j
n=correlator([Fj(m.mpf(0),[],'a'),Vj(m.mpf(2),[],'b')],PT(['a','b']))[()]; kap=1/n
assert abs(correlator([Vj(m.mpf(0),[],'a'),Fj(m.mpf(2),[],'b')],PT(['a','b']))[()]*kap-1)<1e-12
b0=-kap*(kap*n)                # <phi~|b0|phi~> = kap^2 <c dc j|(-c j)>
# the sign b0(c dc j)=-c j is checked from the contour integral of the engine's own b insertion
def b0num(N=40):
    r=0
    for k in range(N):
        w=m.mpf('.5')*m.expjpi(2*m.mpf(k)/N)
        r+=w*w*correlator([[(1,[('c',m.mpf(3),0),('c',m.mpf(3),1),('j',m.mpf(3),0,'a'),('b',w,0)])],[(1,[('c',m.mpf(0),0),('c',m.mpf(0),1),('j',m.mpf(0),0,'b')])]],PT(['a','b']))[()]/N
    return r
assert abs(b0num()*kap**2-b0)<1e-8,(b0num()*kap**2,b0)
def density(ops_at,bulk,bdry,vec,ring):
    """oriented top density on tangent vectors vec=[(bulk vel,bdry vel)]; ops built in word order"""
    k=len(vec); vb=lambda i:[v[0][i] for v in vec]; vx=lambda i:[v[1][i] for v in vec]
    ops=ops_at(bulk,bdry,vb,vx); r=correlator(ops,PT(ring))
    want=tuple(DT[:k])
    return r.get(want,0)*sgn(orient(bulk,bdry,vec)) if k else r.get((),0)*sgn(orient(bulk,bdry,vec))
def test(nP,mP,nQ,mQ,seed):
    """cluster of nP opens + mP closeds | nQ opens + mQ closeds, neighbours in cyclic order"""
    import random; R=random.Random(seed); rr=lambda a,b:m.mpf(str(round(R.uniform(a,b),6)))
    dl=m.mpf(10)**-12; x0=m.mpf(0)
    uP=sorted(rr(-1,1) for _ in range(nP)); zP=[m.mpc(rr(-1,1),rr(.3,1)) for _ in range(mP)]
    xQ=sorted(rr(3,9) for _ in range(nQ)); zQ=[m.mpc(rr(3,9),rr(.5,2)) for _ in range(mQ)]
    tP=['p%d'%i for i in range(nP)]; tQ=['q%d'%i for i in range(nQ)]; cP=['zp%d'%i for i in range(mP)]; cQ=['zq%d'%i for i in range(mQ)]
    # colour ring: cluster opens, cluster closeds, Q opens, Q closeds, contiguous so only the j channel is singular
    ringP=tP+[t for c in cP for t in(c,c+'b')]; ringQ=tQ+[t for c in cQ for t in(c,c+'b')]
    opsc=lambda zs,vb,ts:[Vc(z,m.conj(z),vb(i),[m.conj(m.mpc(w)) for w in vb(i)],t) for i,(z,t) in enumerate(zip(zs,ts))]
    # moduli of each side: generic velocities, sl2 fixed afterwards by orient()
    dimP=nP+1-3+2*mP; dimQ=nQ+1-3+2*mQ
    velP=[([m.mpc(rr(-1,1),rr(-1,1)) for _ in zP],[rr(-1,1) for _ in uP]) for _ in range(dimP)]
    velQ=[([m.mpc(rr(-1,1),rr(-1,1)) for _ in zQ],[rr(-1,1) for _ in xQ]) for _ in range(dimQ)]
    # each side alone; node operator cj is odd, so no coefficient has to be extracted
    N=m.mpf(10)**9
    # cyclic word (P,N)=(N,P): orientation in word order (N,P): put N at -10^9, so the node is FIRST
    def opsP(bulk,bdry,vb,vx): return opsc(bulk,vb,cP)+[Vj(bdry[0],vx(0),'N')]+[Vj(x,vx(i+1),t) for i,(x,t) in enumerate(zip(bdry[1:],tP))]
    bP=density(opsP,zP,[-N]+uP,[(vb,[m.mpf(0)]+vx) for vb,vx in velP],['N']+ringP)
    def opsQ(bulk,bdry,vb,vx): return opsc(bulk,vb,cQ)+[Vj(bdry[0],vx(0),'N')]+[Vj(x,vx(i+1),t) for i,(x,t) in enumerate(zip(bdry[1:],tQ))]
    bQ=density(opsQ,zQ,[x0]+xQ,[(vb,[m.mpf(0)]+vx) for vb,vx in velQ],['N']+ringQ)
    # full disk: word (P,Q); first modulus is d log(delta)
    xs=[x0+dl*u for u in uP]+xQ; zs=[x0+dl*z for z in zP]+zQ
    vec=[([dl*z for z in zP]+[m.mpf(0)]*mQ,[dl*u for u in uP]+[m.mpf(0)]*nQ)]
    vec+=[([dl*w for w in vb]+[m.mpf(0)]*mQ,[dl*w for w in vx]+[m.mpf(0)]*nQ) for vb,vx in velP]
    vec+=[([m.mpf(0)]*mP+list(vb),[m.mpf(0)]*nP+list(vx)) for vb,vx in velQ]
    def opsF(bulk,bdry,vb,vx):
        return opsc(bulk,vb,cP+cQ)+[Vj(x,vx(i),t) for i,(x,t) in enumerate(zip(bdry,tP+tQ))]
    full=density(opsF,zs,xs,vec,ringP+ringQ)
    # eps_n*full = -eps_n1 eps_n2 bP*b0*bQ   =>  s=eps_n/(eps_n1 eps_n2)
    return -bP*b0*bQ/full, dimP, dimQ
if __name__=='__main__':
    S=[]
    for nP,mP,nQ,mQ in ((2,0,2,0),(2,0,3,0),(3,0,2,0),(3,0,3,0),(2,0,4,0),(4,0,2,0),(1,1,2,0),(1,1,3,0),(2,1,2,0),(2,0,1,1),(2,0,2,1),(3,0,1,1),(1,1,1,1)):
        for seed in (1,2):
            s,p1,p2=test(nP,mP,nQ,mQ,seed); S.append(s)
        print(f'opens {nP}|{nQ} closeds {mP}|{mQ}  p1={p1} p2={p2}:  s =',m.nstr(s,10))
        assert abs(abs(s)-1)<1e-6
    assert all(abs(s-S[0])<1e-6 for s in S); print('NUMERICAL: s is the same for every p1,p2,bulk content:',m.nstr(S[0],6))
