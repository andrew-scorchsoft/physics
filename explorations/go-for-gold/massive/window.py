"""Bound from the thrice-subtracted rule using only 0<=-t<=4m^2 (the range de Rham-Tolley accept): largest s0/m^2 for each c3, any d5.
a_3(11->11) = -beta_-^2/96 with beta_- = 3(1-4c3) = beta1-beta3 (beta1+2beta2+beta3=1)."""
import numpy as np;from dual import certificate,bis
if __name__=="__main__":
    bm=[-9,-3,-1,-.3,.3,1,3,9]
    print("beta_-:",bm)
    for x,l in((1.,3),(.9,75),(.5,10),(.5,75),(.5,140),(.01,75)):
        r=[bis(lambda s:certificate(2.,x,np.exp(l),(1-b/3)/4,s0=s,chs=('00','10','11','22'))[0]<-1e-9,.1,1e7,1.05) for b in bm]
        print("x=%.2f log=%d s0max:"%(x,l),["%.3g"%v for v in r],"  s0*beta^2:",["%.3g"%(v*b*b) for v,b in zip(r,bm)],flush=True)
