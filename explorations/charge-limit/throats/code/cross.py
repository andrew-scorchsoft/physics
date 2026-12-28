# Method A (double-precision shooting, nested bisection) at points tabulated by method B
from shoot import *
def tri(De,x,p0,u0):
    D_.setp(De,x,1e-12)
    for w in (.004,.01,.03,.08):
        # c-side below, '-' side above in phi0; u bracket: + on right
        o=D_.triple(p0*(1-w),p0*(1+w),(u0-2.5*w*u0)*De,(u0+1.5*w*u0)*De,50)
        if o[11]<1e-12 and abs(o[0]/p0-1)<.8*w and o[10]<1e-2: return o
    return o
import sys
if __name__=="__main__":
  for De,x,p,u,r in ((12,'1.0',.28450610,.933880,.40839194),(12,'1.1',.15925276,.876605,.73294573),(10,'1.0',.30193167,.907687,.48177151),(10,'1.06',.21092655,.857969,.69123118),(8,'0.96',.43750100,.981240,.46490964),(8,'1.0',.31877144,.859953,.62145662),(7,'0.98',.36471087,.850870,.66854421)):
      o=tri(De,x,p,u);print('D=%d x=%s shooting r=%.8f phi0=%.8f u=%.6f | BVP r=%.8f phi0=%.8f  w=%.0e'%(De,x,o[4],o[0],o[2]/De,r,p,o[10]))
