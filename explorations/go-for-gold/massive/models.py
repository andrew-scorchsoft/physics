"""Named bimetric models at a few mass ratios, and the dRGT constant for beta_- -> 0 inside |t|<=4m^2. beta1+2beta2+beta3=1."""
import numpy as np;from dual import certificate,bis
def par(bm,bp): return (1-bm/3)/4,-(1.5+bp/2-bm)/48
if __name__=="__main__":
    for bm in(-.03,.03,-.1,.1): print("dRGT window, beta_-",bm,"s0*beta_-^2 <",round(bm*bm*bis(lambda s:certificate(2.,1.,20.,(1-bm/3)/4,s0=s,chs=('00','10','11','22'))[0]<-1e-9,.1,1e7,1.03),1),flush=True)
    M={"beta1 only":(1.,1.),"beta2 only (beta1=beta3=0)":(0.,0.),"beta1=beta3, beta2=0":(0.,1.),"beta+=3/8":(0.,.375),"beta3 only":(-1.,1.)}
    for n,(bm,bp) in M.items():
        c3,d5=par(bm,bp);o=[]
        for x,l in((1.,75),(.99,75),(.5,75),(.01,75)):
            o.append(round(bis(lambda s:certificate((s/10)**.5,x,np.exp(l),c3,s0=s,d5=d5)[0]<-1e-8,5,64000,1.03)))
        print(n,"max s0/m^2 for 1/Mg^2 share x=1,.99,.5,.01 (log 75):",o,flush=True)
