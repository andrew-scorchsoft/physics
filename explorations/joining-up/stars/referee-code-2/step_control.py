"""Control for step() in ../referee-code/bounded.py: at low order and a coarse step the remainder matters, so removing it must fail.
usage: python3 step_control.py (it imports from ../referee-code)"""
import sys,os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","referee-code"))
import bounded as b, numpy as np, random
from bounded import *
from scipy.integrate import solve_ivp
from explore2 import g as rhs
b.K=3; ctx.cap=4
random.seed(3)
def run(cut,rad):
    bad=tot=0; orig=b.tube
    for _ in range(150):
        u=[random.uniform(.25,.4),random.uniform(.2,.5),random.uniform(.8,2.),random.uniform(.05,.3),.5]
        c=[arb(x) for x in u]; d=[arb(rad)]*5; h=arb('0.0625')
        try: B=tube(c,d,h,False,ONE)
        except BAD: continue
        if cut: # sabotage: remainder box shrunk to the start box
            c2,d2,_=step(c,d,h,False,ONE,[arb(x) for x in u])
        else: c2,d2,_=step(c,d,h,False,ONE,B)
        w=[x+random.choice([-1,1])*rad for x in u]; V,Y,t,R,L=w
        s=solve_ivp(rhs,(0,float(h.mid())),[V*R,Y*R,t,R,L],args=(1.,),rtol=1e-13,atol=1e-16,method='DOP853').y[:,-1]; v,y,t,r,L=s
        for p,a,e in zip((v/r,y/r,t,r,L),c2,d2): tot+=1; bad+=abs(p-float(a.mid()))>float(e.mid())+float(e.rad())+1e-12
    return bad,tot
print('order 3, h=1/16, exact start: outside',run(False,0.)); print('  with the remainder sabotaged:',run(True,0.)); print('order 3, start box corners 0.01: outside',run(False,.01))
