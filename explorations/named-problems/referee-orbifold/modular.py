# Canonical trace of g on the g^2=-1 twisted sector, by the SL(2,Z) map (0,1)->(2,1) applied to Tr_untw(g q^..).
from core import *
import pickle, cmath, math
pi=math.pi
def kernel_basis(M):            # primitive integer basis of {l: M l=l}
    A=np.array((sp.Matrix(M.tolist())-sp.eye(10)).tolist(),dtype=object)
    m,n=A.shape; V=np.eye(n,dtype=int).astype(object); r=0
    for row in range(m):        # column HNF
        while True:
            nz=[c for c in range(r,n) if A[row,c]!=0]
            if len(nz)<=1: break
            c0=min(nz,key=lambda c:abs(A[row,c]))
            for c in nz:
                if c!=c0: q=A[row,c]//A[row,c0]; A[:,c]-=q*A[:,c0]; V[:,c]-=q*V[:,c0]
        if nz: A[:,[r,nz[0]]]=A[:,[nz[0],r]]; V[:,[r,nz[0]]]=V[:,[nz[0],r]]; r+=1
    return V[:,r:]
Gn=np.array(G.tolist(),dtype=object); Bn=np.array(B.tolist(),dtype=object)
def fr(x): return F(int(sp.Rational(x).p),int(sp.Rational(x).q))
vF=np.vectorize(fr,otypes=[object])
Bf=vF(Bn); Gf=vF(Gn)
def inv(M): return vF(np.array(sp.Matrix(M.tolist()).inv().tolist(),dtype=object))
KB={}
def kdata(g):
    key=str(g.M.tolist())
    if key not in KB:
        V=kernel_basis(g.M); Gk=V.T.dot(Gf).dot(V); KB[key]=(V,Gk,inv(Gk))
    return KB[key]
def sector(g):
    """V basis of K_g, Gram, dual coords; v_g in basis coords (rational)"""
    V,Gk,Gi=kdata(g); ch=[g.s(V[:,a]) for a in range(V.shape[1])]
    return V,Gk,Gi,Gi.dot(np.array(ch,dtype=object))
def amb(V,c): return Bf.dot(V.dot(c))
def coords(V,Gk,Gi,p):     # coords in K-basis of ambient vector p in span
    e=np.array([F(0)]*10,dtype=object); et=vF(np.array(eta.tolist(),dtype=object))
    return Gi.dot((Bf.dot(V)).T.dot(et).dot(p))
def incoset(g,p):          # p (ambient, in span K_g) in K_g*+v_g ?
    V,Gk,Gi,v=sector(g); c=coords(V,Gk,Gi,p)
    return all(t.denominator==1 for t in Gk.dot(c-v))
def det(M): return abs(fr(sp.Matrix(M.tolist()).det()))
def gauss(g,plist,N=4,sg=(1,3)):
    """coefficient of q^{p^2/2} in Theta_g/(eta^nL etabar^nR) at gamma tau, gamma=(1 0;2 1), for p in plist (ambient)"""
    V,Gk,Gi,v=sector(g); r=V.shape[1]; vol2=float(det(Gk))
    # cosets of (K*+v)/(N K): enumerate K*/NK = coordinates Gi*n modulo N Z^r
    S=set(); frontier=[tuple([F(0)]*r)]; S.add(frontier[0])
    gens=[Gi[:,a] for a in range(r)]
    while frontier:
        nf=[]
        for s in frontier:
            for e in gens:
                t=tuple((a+b)%N for a,b in zip(s,e))
                if t not in S: S.add(t); nf.append(t)
        frontier=nf
    assert len(S)==int(det(Gk))*N**r
    arr=np.array([[float(a) for a in s] for s in S])+np.array([float(a) for a in v]); Gd=Gk.astype(float)
    q=np.einsum('ab,bc,ac->a',arr,Gd,arr)
    # phase must be constant on cosets: check with shifts
    for a in range(r):
        w=np.zeros(r); w[a]=N; x=arr+w; assert np.allclose(np.exp(-2j*pi*np.einsum('ab,bc,ac->a',x,Gd,x)),np.exp(-2j*pi*q))
    out=[]
    for p in plist:
        c=np.array([float(t) for t in coords(V,Gk,Gi,p)])
        out.append(np.sum(np.exp(-2j*pi*q+2j*pi*arr.dot(Gd).dot(c)))/(vol2*N**r)*cmath.exp(2j*pi*(2/24)*(sg[0]-sg[1])))
    return out
def osc(tau,th):          # one complex boson plane, oscillator+vacuum trace with e^{2 pi i th}
    q=lambda x:cmath.exp(2j*pi*tau*x); r=q(-1/12); w=cmath.exp(2j*pi*th); n=1
    while abs(q(n))>1e-18: r/=(1-w*q(n))*(1-q(n)/w); n+=1
    return r
def osc_const():
    t=0.03+1.7j; gt=t/(2*t+1); Q=cmath.exp(2j*pi*t)
    lead=lambda s:osc(gt,.25)**2*(osc(gt,.5)).conjugate()
    # expected left: twist 1/2, insertion +-i on halfmodes: q^{1/12}prod 1/((1-+i q^{n-1/2})..)^2; right untwisted with -1 insertion
    L=cmath.exp(2j*pi*t/12); R=cmath.exp(-2j*pi*t/12); n=1
    while abs(Q)**(n-.5)>1e-18:
        h=cmath.exp(2j*pi*t*(n-.5)); L/=((1-1j*h)*(1+1j*h))**2; R/=(1+Q**n)**2; n+=1
    return osc(gt,.25)**2/L, (osc(gt,.5)/R).conjugate()
def fermion_check():
    """V-S lattice sums at gamma tau versus sum over V-S+2a with e^{2 pi i s a.p - i pi s a.2a}; returns s"""
    import itertools as it
    rg=[x/2 for x in range(-13,14)]
    ints=[x for x in rg if x==int(x)]; hf=[x for x in rg if x!=int(x)]
    V=np.array([p for p in it.product(ints,repeat=4) if sum(p)%2==1 and sum(x*x for x in p)<34]); S=np.array([p for p in it.product(hf,repeat=4) if sum(p)%2==0 and sum(x*x for x in p)<34])
    def Z(t,b,a,ph):
        r=0
        for X,s in ((V,1),(S,-1)):
            P=X+b; r+=s*np.sum(np.exp(1j*pi*t*(P**2).sum(1)+2j*pi*P.dot(a)))
        et=cmath.exp(2j*pi*t/24)
        for n in range(1,60): et*=1-cmath.exp(2j*pi*t*n)
        return r*ph/et**4
    u=np.array([.25,-.21,.06,.03]); t=0.1+.55j; o=np.zeros(4)
    lhs=Z(t/(2*t+1),o,u,1)
    return {s:[lhs/Z(t,2*u,s*u,cmath.exp(-1j*pi*s*2*u.dot(u))) for u,lhs in ((w,Z(t/(2*t+1),o,w,1)) for w in (u,u*1.3,np.array([.5,.01,.1,-.2])))] for s in (1,-1)}
if __name__=='__main__':
    print('fermion s test (error):',fermion_check()); print('osc consts',osc_const())
