"""Referee B. How much infrared logarithm do the functionals tolerate, and which log is needed if positivity is demanded only for b<L?
Paper: the pole Q/q^2 becomes Q(1-J_0(qL))/q^2, so the log is ln(mL). 2102.08951 section 3.7: keep the pole, drop q<q_min, and ask positivity only for b<b_max.
With phi(0)>0 and phi'(0)<0, the transform at large beta=b sqrt(T) is -phi'(0)/beta^3 - phi(0) eps^2/2 (eps=q_min/sqrt(T)), so eps^2=2|phi'|/(phi beta_max^3): the log grows as (3/2) ln b_max."""
import json,os,numpy as np
from numpy.polynomial import chebyshev as C
here=os.path.dirname(os.path.abspath(__file__));act={16000:-.1195,5000:-.0527,900:-.0501}
for d in json.load(open(os.path.join(here,'..','functionals.json')))['functionals']:
    T,s0=d['T'],d['s0'];c=np.array(d['coefficients'])[:6];p0=np.array([C.chebval(-1.,r) for r in c]);d0=np.array([-2*C.chebval(-1.,r)+2*C.chebval(-1.,C.chebder(r)) for r in c])
    slope=p0.sum()/4/T;tol=140-act[s0]/slope;K=(2*abs(d0)/p0).min();o=[]
    for lm in(76,103,108,139):
        lb=lm+.5*np.log(T);le=.5*np.log(K)-1.5*lb         # ln eps
        o.append(-le-.5*np.log(T)-np.euler_gamma+np.log(2)) # the ln(mL) that the paper's formula would need to reproduce int_eps phi du/u
    print("s0=%d: all phi_h(0)>0 %s, all phi_h'(0)<0 %s; tolerates ln(mL) up to %.0f (y=0). Equivalent log if only b<L is positive, for ln(mL)=76,103,108,139:"%(s0,(p0>0).all(),(d0<0).all(),tol),np.round(o).astype(int))
