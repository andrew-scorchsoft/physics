from ser import *; import sys
K=int(sys.argv[1]); N=int(sys.argv[2]); prec=int(sys.argv[3]); T=float(sys.argv[4])
ctx.prec=prec; ctx.cap=N+2
t=time.time(); f,C=series(K,N); r=resolv(f,C); print('t',time.time()-t,flush=True)
P=arb_poly(r)
# composite Gauss-Legendre nodes, panels of 0.25, 12 nodes -> evaluate multipoint
g,w=np.polynomial.legendre.leggauss(12); h=0.25; n=int(round(T/h))
x=np.concatenate([(i+.5+.5*g)*h for i in range(n)]); W=np.tile(w*h/2,n)
v=P.evaluate([arb(float(y))**4 for y in x])
rad=max(float(z.rad()) for z in v); val=np.array([float(z.mid()) for z in v])
print('max radius',rad,'time',time.time()-t)
np.savez(f'r{K}.npz',x=x,w=W,r=val,T=T)
for y in np.arange(8,T+.01,.5): 
    z=P(arb(float(y))**4); print(y,z.str(8))
