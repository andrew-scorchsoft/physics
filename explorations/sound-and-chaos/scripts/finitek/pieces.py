"""Piecewise family: charge H->h outside throat; throat u=d growing tau by t; then RN with charge h->1.
2/t = h d/(k(H-h)) + d/(h[(H-1)/H + k(h-1)]) - 1 ; delta = 2 n d e^-t/(d+k h)"""
import numpy as np
def best(n,xi):
    d=n+1;k=n-1;H=1+xi;h=np.linspace(1,H,200001)[:-1]
    g=h*d/(k*(H-h))+d/(h*((H-1)/H+k*(h-1)))-1
    t=np.where(g>0,2/np.where(g>0,g,1),np.inf)
    v=d*np.exp(-t)/(d+k*h);i=v.argmin();return v[i],h[i],t[i],v[0]
if __name__=="__main__":
  for n in(2,3,5):
      for xi in(.03,.1,.3,.5,.7,1,1.5,2,3,5,8,10,12,14):
            v=best(n,xi);d=n+1;k=n-1;a=k*xi/d
            print(n,xi,'best %.5f h=%.4f t=%.3f | h=1: %.5f | RN %.5f | homog %.5f'%(*v,d/(d+k*(1+xi)),d/(2*n)*np.exp(-2*a/(1-a)) if a<1 else 0))
