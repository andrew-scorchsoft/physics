import time
from sol import *
P=Prob(nw=28,ns=75,s0=-4,s1=11,n=1.,sc=4.7,L=1.2,kap=6.5); u=P.vac()
t=time.time(); P.pt(u,1.); print('pt',time.time()-t)
t=time.time(); r=P.system(u,.3,1.); print('sys',time.time()-t)
t=time.time(); P.solve(r); print('solve',time.time()-t)
