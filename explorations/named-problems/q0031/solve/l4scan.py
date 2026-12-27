import numpy as np
from gnum import *; from family import solve
ys=np.concatenate([np.geomspace(.03,.6,60),np.linspace(.62,25,4000)]); B=cutbasis(4,ys)
f=lambda t:(np.array([float(x) for x in solve(4,{4:0})[0]])+t*V,-4-t/64)
V=np.array([float(x)-float(y) for x,y in zip(solve(4,{4:1})[0],solve(4,{4:0})[0])])
b3,_=f(0); G3=-4+b3@B; D=-1/64+V@B
# critical t: -G3/D real on the lip
r=-G3/D; i=np.where(np.diff(np.sign(r.imag))!=0)[0]
crit=[(r[j].real-(r[j+1].real-r[j].real)*r[j].imag/(r[j+1].imag-r[j].imag),ys[j]) for j in i if abs(r[j]-r[j+1])<.5*abs(r[j])+50]
print("critical t (zero sits on the cut), y:",[(round(float(a),3),round(float(b),3)) for a,b in crit][:40]); print("alpha=0 at t=-256")
c=sorted([float(a) for a,_ in crit if abs(a)<1e7]+[-256.]); mids=[c[0]-100-abs(c[0])]+[(x+y)/2 for x,y in zip(c,c[1:])]+[c[-1]+100+abs(c[-1])]
for t in mids:
    b,al=f(t); g=al+b@B; W=wind(g); print("t=%.4g alpha=%.3g lip/pi=%.3f zeros=%d"%(t,al,W,round(-W-1)))
