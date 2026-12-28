from star import *
# small amplitude check then map e2(p0,w0)
s=Star(4,4.,50)
u=s.guess(.05,3.2)
u,T=s.solve(u,.05,3.95)
print(s.obs(u),T[-1])
