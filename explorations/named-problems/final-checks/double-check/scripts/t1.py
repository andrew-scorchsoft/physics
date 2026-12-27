from ser import *; import sys
K=int(sys.argv[1]); N=int(sys.argv[2]); prec=int(sys.argv[3])
print(K,'moments',moments(K),'F0',coeffs(K)[1],float(coeffs(K)[1].p)/float(coeffs(K)[1].q))
ctx.prec=prec; ctx.cap=N+2
t=time.time(); f,C=series(K,N); r=resolv(f,C); print('t',time.time()-t)
P=arb_poly(r)
for x in [0,.25,.5,1,1.5,2,2.5,3,4,5,6,7,8]:
    v=P(arb(x)**4); print(x,v.str(12), (v*arb(x)**6).str(6), 'f',arb_poly(f)(arb(x)**4).str(6))
print(time.time()-t)
