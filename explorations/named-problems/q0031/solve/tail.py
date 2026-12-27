"""Late-time averaged Green function of the L=5 example inside the cone, in high precision; compare tau^-6 law."""
from flint import arb,acb,ctx,fmpq,arb_series
from certify import Op,pi,s6
from family import solve
ctx.prec=400
b,a=solve(5,{4:230,5:-80}); O=Op(b,a)
c=O.lam[2]/s6; print("c =",c.str(8))
N=24; X=[arb.legendre_p_root(N,k,weight=True) for k in range(N)]
nodes=[]; edges=[arb(k)/8 for k in range(0,32*8+1)]
edges=[arb(0)]+[arb(2)**-k for k in range(40,3,-1)]+edges[1:]
for l,r in zip(edges,edges[1:]):
    for x,w in X:
        y=((l+r)/2+(r-l)/2*x).mid(); g=O.lip(y*y)/s6; nodes.append((y,(w*(r-l)/2*y*y*g.imag/abs(g)**2).mid()))
for tau in (5,10,20,40,60,80,100,120,160,240):
    s=arb(0)
    for y,w in nodes: s+=w*(y*tau).bessel_j(1)
    G=-s/tau/(2*pi**2); print("tau",tau,"G",G.str(6),"G tau^6 pi/(32c^2)",(G*arb(tau)**6*pi/(32*c*c)).str(6))
