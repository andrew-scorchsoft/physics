from light import *
b=Br.load('sol/w100_start.pkl','w100'); b.tangent()
if b.tan[0][...,6].sum()<0: b.tan=(-b.tan[0],-b.tan[1])
print(run(b,h=.3,hmax=5.,nmax=60,tmax=5000,stop=lambda b:b.a>20,XT=1e-6))
