"""Outside anchor away from Kaehler-Einstein: AdS5 x CP2 x T2, dual (KK/winding-neutral sector) to AdS5 x S5, whose spectrum is known.
Prediction written before running: the torus-neutral 8 of SU(3) should be the U(1)-neutral 8's of the IIB towers on S5:
 s k=2: -4 | dilaton-axion k=2: 12,12 | [2,0,2] and [2,2,2] gravitons k(k+4): 12,32 | two-form doublet k=2: 0,0 and 32,32 | t k=2: 60"""
import sys; from coords11d import *
f=struct(su3()); sp=Space(f,[2,3,4,5,None,None],[0,1,6,7]); md=modes(sp); print({k:len(v) for k,v in md.items()})
js=sp.inv(4,False,False); print('invariant 4-forms',len(js))
k=float(sys.argv[1]) if len(sys.argv)>1 else 1.; r=eval(sys.argv[2]) if len(sys.argv)>2 else 1.
met=np.diag([1,1,1,1,1,r])
def un(p): return met,p[-1],sum(c*j for c,j in zip(p,js))
def fun(p): q=residual(*background(sp,*un(p)),k=k); return np.concatenate([q.real,q.imag])
rng=np.random.default_rng(2)
for _ in range(20):
    q=least_squares(fun,np.append(rng.normal(size=len(js)),1.5),xtol=1e-15,ftol=1e-15,gtol=1e-15)
    if q.cost<1e-20: break
met,L,G=un(q.x); w,lin=spectrum(sp,background(sp,met,L,G),md,L,k=k)
print(f'CP2xT2, CS {k}, torus ratio {r}: L={L:.6f} resid^2={q.cost:.0e} linearity {lin:.0e} max|Im| {abs(w.imag).max():.0e}, {len(w)} modes'); print(np.array2string(w.real,precision=8,suppress_small=True))
