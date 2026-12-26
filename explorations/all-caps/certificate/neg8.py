# the falsified eta equation (forcing lowered by 8): sign found by ordinary numerics on each leaf of run/neg8_*
import glob
from collections import Counter
from scipy.integrate import solve_ivp
from num2 import rhs
def go(s,f):
    th=s*f
    def R(x,u): d=rhs(x,u,s,f); d[4]-=8; return d
    e=[lambda x,u,i=i:u[i] for i in (1,2)]
    for g in e:g.terminal=True
    return solve_ivp(R,(-7,4),[1/3,1,3,(4/3+2*th)/5,1+27*th],method='RK45',rtol=1e-7,events=e,max_step=.2).y[4].min()
c=Counter()
for fn in glob.glob('run/neg8_?.txt'):
    for l in list(open(fn))[::4]:
        p=l.split()
        if p[0] in('OK','FAIL'):
            ls,i,lf,j=map(int,p[1:5]); m=min(go((i+a)/2**ls,(j+b)/2**lf) for a in(0.02,.98) for b in(.02,.98)); c[p[0],'goes negative' if m<=0 else 'stays positive']+=1
print(dict(c))
