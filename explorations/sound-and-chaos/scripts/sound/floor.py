import numpy as np
from flow import bound
for n in (2,3):
    for c in (0,.05,.1,.15,.2,.3,1/n):
        if c<=1/n:print(n,round(c,3),'vB2>=%.4f vB>=%.4f | NEW %.4f | (1+c2)/2 %.4f max %.4f'%(bound(n,1-c),bound(n,1-c)**.5,(n-1)/(2*n)+c,(1+c)/2,(n+1)/(2*n)))
# symbolic check of U steps
import sympy as sp
a,t,n,S,c=sp.symbols('a t n S c',positive=True);t1=2*a/(1-a);e1=1-(1-a)*t/2
G1=-sp.diff(e1**2,t)-2*sp.diff(e1,t)**2
print(sp.simplify(sp.integrate(G1,(t,0,t1))-a),sp.simplify((G1.subs(t,t1))-(1-a)**2/2),sp.simplify(sp.diff(G1*sp.exp(t),t)*sp.exp(-t)-(1-a)*(a-(1-a)*t/2)))
A=(n*S-n+1)/(n+1);print(sp.simplify(-2*A/(1-A)-(2-2*(n+1)/(n*(2-S)))))
g=sp.exp(2-2*(n+1)/(n*(1+c)))*(n+1)/(2*n)
import numpy as np
print('min over n of U-c2 (neutral):',min((bound(k,1-x)-x) for k in range(2,60) for x in np.linspace(-.9,1/k,400)))
