from referee_star import *
from scipy.optimize import minimize_scalar
for s in (1,.5,1/3):
    a=build(None,[(300,s,1)])
    for ns in (8,16,40,120):
        r=minimize_scalar(lambda h:-seq(a,[h],ns)[0,0],bounds=(.05,2),method="bounded",options=dict(xatol=1e-9))
        o=seq(a,[r.x],ns)[0]; print(s,ns,r.x,o, "C",o[0]*MS/o[1])
    print(" modes below/above",seq(a,[r.x*.99,r.x*1.01],40)[:,4:])
b=crust();print("psat",b[2]/MEV,"esat",b[3]/MEV)
# full SLy check: 3-piece Read
