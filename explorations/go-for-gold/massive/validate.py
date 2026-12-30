"""x=1 must reproduce the independent dRGT code. Find the map (b2,b3)->(c3,d5) on one amplitude, test it on others."""
import sys
def published():
    """Fixed-t limits of the leading high-energy table of Herber-Flinckman-Hassan 2609.10760 (their Mpl^2 = half the reduced one; Q-/Q+ = 2x-1) against exact.py."""
    import sympy as sp;x,c,d,m,p=sp.symbols('x c3 d5 bm bp');sub={c:(1-m/3)/4,d:-(sp.Rational(3,2)+p/2-m)/48}
    ours={'a3 11->11':-sp.Rational(3,32)*(4*c-1)**2,'t s^2 00->00':(36*c*c-4*c*x+x+64*d)/6,'t s^2 10->10':(144*c*c+24*c+384*d+1)/96,'t s^2 11 even part':sp.Rational(9,64)*(4*c-1)**2}
    # -s t u -> +s^2 t ; 11->11: -s^3/192 and 1-1->1-1: -u^3/192=(s+t)^3/192 -> even part 3 s^2 t/(2*192)
    hfh={'a3 11->11':-2*m*m/192,'t s^2 00->00':2*(2*m*(2*x-1)+3*m*m+3-8*p)/144,'t s^2 10->10':2*(m*m+4*(1-p))/192,'t s^2 11 even part':2*m*m*sp.Rational(3,2)/192}
    for k in ours: print(k,"difference:",sp.expand(ours[k].subs(sub)-hfh[k]))
published()
sys.path.insert(0,'../scouts/fields')
import numpy as np,drgt_amp as D,bigamp as A
from scipy.optimize import least_squares
D.SGN=-1.;D.NRM=2.
s=np.array([11.3+2j,23.+1j,40-7j]);t=-1.7
for bb in((0.,0.),(.3,-.2)):
    M=A.amps(s,t,1.,*bb,[(0,0,0,0),(1,1,1,1),(1,0,1,0),(2,1,2,1)])
    f=lambda v:np.concatenate([(lambda r:[r.real,r.imag])(D.amp(s[i],t,l1,l2,*v)-M[k,i]) for i in(0,1) for k,(l1,l2) in enumerate([(0,0),(1,1)])])
    best=min((least_squares(f,g,xtol=1e-14,ftol=1e-14) for g in((.1,0),(.3,.1),(-.2,-.1))),key=lambda r:r.cost)
    chk=max(abs(D.amp(s[i],t,l1,l2,*best.x)-M[k,i]) for i in(2,) for k,(l1,l2) in((2,(1,0)),(3,(2,1))))
    print(bb,"c3,d5=",best.x,"cost",best.cost,"held-out error",chk,"size",abs(M).max())
