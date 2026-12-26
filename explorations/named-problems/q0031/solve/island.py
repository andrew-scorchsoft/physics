import numpy as np
from gnum import *; from family import solve
from map5 import B,ys
f=lambda b4,b5:(np.array([float(x) for x in solve(5,{4:b4,5:b5})[0]]),-4-b4/64-b5*31/640)
b0,_=f(0,0);u4=f(1,0)[0]-b0;u5=f(0,1)[0]-b0
r=[]
for b4 in np.arange(130,340,2.):
    for t in np.arange(-.40,-.28,.001):
        b5=b4*t; b=b0+b4*u4+b5*u5; al=-4-b4/64-b5*31/640; g=al+b@B
        if al<0 and abs(wind(g)+1)<.2: r.append(((abs(g)/np.minimum(ys**2,1)).min(),b4,b5))
r=np.array(r); print(len(r),"b4 range",r[:,1].min(),r[:,1].max()); i=r[:,0].argmax(); print("best margin",r[i]); 
for q in ((250,-86),(240,-83),(256,-88),(224,-78),(240,-82),(230,-80),(220,-76),(200,-70)):
    b=b0+q[0]*u4+q[1]*u5; g=-4-q[0]/64-q[1]*31/640+b@B; print(q,wind(g),(abs(g)/np.minimum(ys**2,1)).min(), solve(5,{4:q[0],5:q[1]})[0][:4], solve(5,{4:q[0],5:q[1]})[1])
