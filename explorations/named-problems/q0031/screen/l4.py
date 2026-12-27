from box import *
from chk import solve_b,g
from mpmath import mp,mpf,mpc,findroot
ys=np.concatenate([np.geomspace(.01,.5,200),np.linspace(.5,60,9000)])
G=basis(5,ys)
def wind(b,a):
    v=a+G[:,:len(b)]@b; ph=np.unwrap(np.angle(v)); return round((ph[0]-ph[-1])/np.pi-1,2)
prev=None
for t in np.concatenate([-np.geomspace(1e-3,1e6,400)[::-1],np.geomspace(1e-3,1e6,400)]):
    a,b=solve_b(4,{4:mpf(float(t))}); w=(wind(np.array([float(x) for x in b]),float(a)),bool(a<0))
    if w!=prev: print("L4 b4=%.4g zeros,a<0:"%t,w,"a=%.3f"%float(a)); prev=w
# fraction of random L5 plane near found point
import itertools
print("L5 plane rows b4, cols b5")
B5=[-80,-60,-50,-40,-35,-30,-20,-10,-1,1,10]
print(B5)
for b4 in [10,30,60,80,102,130,160,200]:
    r=[]
    for b5 in B5:
        a,b=solve_b(5,{4:mpf(b4),5:mpf(b5)}); r.append(wind(np.array([float(x) for x in b]),float(a)))
    print(b4,r)
a,b=solve_b(3,{})
import scipy.optimize as so
xg2,wg2=np.polynomial.legendre.leggauss(600)
from scipy.special import kv
s2=(xg2+1)*3;w2=3*wg2;V2=float(C)*s2**4
F=sum(float(bb)*V2**n/float(mp.factorial(n)) for n,bb in enumerate(b))*np.exp(-V2)*s2**2*w2
gg=lambda Z: float(a)+4*np.pi/np.sqrt(Z)*(F*kv(1,np.sqrt(Z)*s2)).sum()
Zs=[(abs(gg(x+1j*y)),x,y) for x in np.arange(-15,10,.25) for y in np.arange(.5,15,.25)]
m=min(Zs);print("minimal zero near",m); print(mp.nstr(findroot(lambda z:g(z,a,b),mpc(m[1],m[2])),12))
