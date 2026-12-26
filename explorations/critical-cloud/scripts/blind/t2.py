import re
s=open('turn.py').read().split("rho=0\nfor")[0]; exec(s)
f=lambda Pc:star(Pc,1.,8.,1.3,0,.7,.9)
Ps=np.linspace(8.02,8.6,15)
for P in Ps:
    h=1e-3; print(round(P,3),(f(P+h)[0]-f(P-h)[0])/2/h, f(P)[2], f(P)[0]/f(P)[1])
