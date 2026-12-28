from light import *
b=Br.load('sol/w100_k007.pkl','w100'); b.k=7; b.tangent()
if b.tan[0][...,6].sum()<0: b.tan=(-b.tan[0],-b.tan[1])
print(b.regrid(100,30,3.8,(.68,.28,1.5))); b.rec('start')
print(run(b,h=1.5,hmax=5.,nmax=60,tmax=5000,stop=lambda b:b.a>20,XT=1e-6,nymax=132,ntmax=40))
