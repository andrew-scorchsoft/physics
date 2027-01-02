"""Fix k4,k5 by closure on the vector multiplet, and the action coefficients by invariance. k=2, mod p, Grassmann-valued fermions."""
from eng import *
rng=np.random.default_rng(3)
def rnd(M,nth,net,bos_even=True):
    """bosons: body + eta-bilinear none ; fermions linear in eta generators"""
    G=M.G;f={}
    for n in M.names():
        sh=M.shape(n)
        if n[0] in('mu','mub','la'):
            f[n]=sum(G.gen(nth+i,rng.integers(0,P,sh)) for i in range(net))%P
        else: f[n]=G.const(rng.integers(0,P,sh))
    return f
def params(G,i):
    return [[G.gen(i,[[rng.integers(0,P)]]) for A in range(4)] for a in(0,1)]
def add(f,h,c=1): return {n:(f[n]+c*h[n])%P for n in f}
def deriv(M,f,h,g):
    """directional derivative of V_g along h (h nilpotent of order2: contains a theta) : V(f+h)-V(f)"""
    return add(M.s(add(f,h),g),M.s(f,g),-1)
def closure(k4,k5,seed=0,show=False):
    global rng; rng=np.random.default_rng(seed)
    G=Alg(4);M=Model(2,G,True,k4,k5); f=rnd(M,2,2); g1=params(G,0);g2=params(G,1)
    d1=M.s(f,g1);d2=M.s(f,g2)
    a=deriv(M,f,d1,g2); b=deriv(M,f,d2,g1)     # (1st vary with d1 inside V_g2)
    c=add(a,b,-1)
    # expected gauge parameter G12 ~ e^{ab} g1_aA g2_bC chi^{AC}
    Om=G.zero(2,2)
    for a_ in(0,1):
        for A in range(4):
            for C in range(4):
                if A!=C:
                    gg=G.mul(g1[a_][A],g2[1-a_][C]); X=M.chi(f,A,C)
                    for i in range(16):
                        if gg[i,0,0]:
                            for j in range(16):
                                if not i&j and X[j].any(): Om[i|j]=(Om[i|j]+ep[a_][1-a_]*gg[i,0,0]*X[j])%P
    R=rep(Om,2,True); res={}
    for n in M.names():
        k=n[0]
        if k=='w' or k=='mu': t=G.mul(R,f[n])
        elif k in('wb','mub'): t=(-G.mul(f[n],R))%P
        else: t=(G.mul(Om,f[n])-G.mul(f[n],Om))%P
        ok=[ (c[n]-s_*t)%P for s_ in(1,-1)]
        res[n]=[not o.any() for o in ok]
    return res
if __name__=="__main__":
    best=None
    cand=[1,2,4,pow(2,P-2,P),pow(4,P-2,P),pow(8,P-2,P)]; cand+= [-c%P for c in cand]
    r=closure(1,1); print({n:v for n,v in r.items() if n[0] in('w','wb','X')})
    for k4 in cand:
        r=closure(k4,1)
        la=[v for n,v in r.items() if n[0]=='X']
        if all(x[0] for x in la) or all(x[1] for x in la): print('chi closes k4=',k4, k4-P); best=k4; break
    for k5 in cand:
        r=closure(best,k5)
        la=[v for n,v in r.items() if n[0] in('X','la','D')]
        if all(x[0] for x in la) or all(x[1] for x in la): print('vector closes k5=',k5,k5-P); break
    print({n:v for n,v in r.items()})
