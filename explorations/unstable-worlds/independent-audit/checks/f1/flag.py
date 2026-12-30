"""Background solver: finds flux, L (and s2 near GUESS, or fixed s2) from the full 11D residual. No formula for the curve or the fluxes is used."""
import sys,time; from coords11d import *
f=struct(su3()); sp=Space(f,list(range(6)),[6,7]); md=modes(sp); print({k:len(v) for k,v in md.items()})
js=sp.inv(4,False,False)
def solve(s1,s2=None,**kw):
    def un(p):
        a=[1/s1,1/p[4],1.]; met=np.diag(np.repeat(a,2)); return met,p[3],sum(c*j for c,j in zip(p[:3],js))
    fix=(lambda p: np.append(p,s2)) if s2 else (lambda p:p)
    def fun(q): p=fix(q); met,L,G=un(p); r=residual(*background(sp,met,L,G),**kw); return np.concatenate([r.real,r.imag])
    best=None; GUESS=globals().get("GUESS"); rng=np.random.default_rng(1)
    for _ in range(12):
        q=np.concatenate([rng.normal(size=3)*2,[1.5]]+([[GUESS]] if not s2 else [])); q=least_squares(fun,q,xtol=1e-15,ftol=1e-15,gtol=1e-15,bounds=([-np.inf]*3+[.3]+([] if s2 else [GUESS-.05]),[np.inf]*3+[5]+([] if s2 else [GUESS+.05])))
        if best is None or q.cost<best.cost: best=q
        if best.cost<1e-20: break
    p=fix(best.x); return p,best.cost,un(p)
