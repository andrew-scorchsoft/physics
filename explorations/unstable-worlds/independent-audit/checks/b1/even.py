from sub import *
r=[]
for lo,hi in ((2,6.8644712744),(29.1355287257,68)):
    r.append(min((low(a:=roots(m),fluxes(a),plus)[0],m) for m in np.linspace(lo,hi,400)))
print('even sector minimum over grid (boomerang, triangle):',r)
