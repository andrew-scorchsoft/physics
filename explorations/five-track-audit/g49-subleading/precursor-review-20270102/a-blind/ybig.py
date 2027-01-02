from closedSU import *
ctx.prec=1500
for k,N in ((1,2),(1,3),(1,4),(2,3)):
    for y in (20,80,320):
        c=Cr(k,N,y); print(k,N,y,'U',c[0].real.str(12,radius=False),'SU',CSU(k,N,y).real.str(12,radius=False),flush=True)
