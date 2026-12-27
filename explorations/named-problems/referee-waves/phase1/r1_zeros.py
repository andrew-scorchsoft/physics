"""Referee: g on the cut, winding count, sign of Im g, and the L=4 sweep. Own derivation:
K1(-i x) = -(pi/2)(J1(x)+iY1(x)); with sqrt(Z)=-i xi:  g = a + (2pi^2/xi) int w s^2 (Y1(xi s) - i J1(xi s)) ds,
w = sum b_n (C s^4)^n/n! exp(-C s^4)."""
import numpy as np
from scipy.special import j1,y1,k1,kv
from math import factorial,pi,sqrt
C=pi/24; r6=sqrt(6)
xg,wg=np.polynomial.legendre.leggauss(60)
def grid(S=4.6,P=24):
    e=np.linspace(0,S,P+1); h=(e[1:]-e[:-1])/2; m=(e[1:]+e[:-1])/2
    return (m[:,None]+h[:,None]*xg).ravel(), (h[:,None]*wg).ravel()
s,ws=grid()
def w(b): 
    v=C*s**4; return sum(bn*v**n/factorial(n) for n,bn in enumerate(b))*np.exp(-v)
_c={}
def gcut(xi,a,b):
    W=w(b)*s*s*ws; k=(len(xi),xi[0])
    if len(xi)>100:
        if k not in _c: X=np.outer(xi,s); _c[k]=(y1(X),j1(X))
        Y,J=_c[k]
    else: X=np.outer(xi,s); Y,J=y1(X),j1(X)
    return a+2*pi**2/xi*((Y@W)-1j*(J@W))
def gz(Z,a,b):
    r=np.sqrt(Z+0j); return a+4*pi/r*np.sum(ws*w(b)*s*s*kv(1,r*s))
def fam4(A): return A/r6, np.array([-3*A-8,47*A+152,-148*A-528,168*A+640,-64*A-256])/r6
L5=(-119/32/r6, np.array([125/32,-1505/32,1255/8,-1055/4,230,-80])/r6)
BD=(-4/r6,np.array([4,-36,64,-32])/r6)
xi=np.concatenate([np.geomspace(1e-2,.3,300),np.linspace(.3,25,2500)[1:]])
def count(a,b):
    h=gcut(xi,a,b); h=h/xi**2              # -> 1 as xi->0
    ph=np.unwrap(np.angle(h)); d=ph[0]-ph[-1]
    # end phase = arg(a): replace tail by exact constant
    # gcut is the LOWER lip (Z=-xi^2-i0), so the upper-lip phase gain is -d
    return round(-d/pi-1,4), round(np.max(np.abs(np.diff(ph))),3), round(np.min(np.abs(gcut(xi,a,b))/np.minimum(xi**2,1)),5)
if __name__=="__main__":
    print("conv check, small xi g/xi^2:",gcut(np.array([.02,.05,.1]),*L5)/np.array([.02,.05,.1])**2)
    for nm,m in (("BD",BD),("L5",L5)): print(nm,"zeros:",count(*m))
    # independent check: cut value as limit of the complex-plane formula
    for x in (.7,1.7,3.): print("cut vs plane",gcut(np.array([x]),*L5)[0], gz(-(x*x)+1e-9j,*L5))
    h=gcut(xi,*L5); i=np.argmin(abs(h)/np.minimum(xi**2,1)); print("min |g|/min(xi^2,1) on cut at xi=",xi[i],abs(h[i]),"max phase", np.angle(h).max(),np.angle(h).min())
    # brute zero search in the plane by Newton from many starts
    from scipy.optimize import root
    lr=np.linspace(-2,5.5,140); th=np.linspace(0,pi-1e-6,120)
    for nm,m in (("BD",BD),("L5",L5),("L4 A=-9",fam4(-9.)),("L4 A=-1",fam4(-1.))):
        G=np.array([[abs(gz(np.exp(l+1j*q),*m))/min(1,np.exp(l)) for q in th] for l in lr]); z=set()
        for a_ in range(1,139):
            for b_ in range(0,120):
                nb=G[max(a_-1,0):a_+2,max(b_-1,0):b_+2]
                if G[a_,b_]==nb.min():
                    z0=np.exp(lr[a_]+1j*th[b_])
                    r=root(lambda v:[(f:=gz(v[0]+1j*v[1],*m)).real,f.imag],[z0.real,z0.imag],tol=1e-12)
                    if r.success and np.hypot(*r.fun)<1e-8 and np.hypot(*r.x)>1e-2: z.add((round(r.x[0],5),round(abs(r.x[1]),5)))
        print(nm,"min |g|/min(1,|Z|) on plane grid:",G.min(),"zeros in upper half:",z)
    # sign changes of Im g
    for nm,m in (("BD",BD),("L5",L5),("L4 A=-4",fam4(-4.)),("L4 A=-9",fam4(-9.))):
        q=gcut(xi,*m).imag; xx=xi
        ok=abs(q)>1e-10; sg=np.sign(q[ok]); print(nm,"Im g sign changes at xi=",xx[ok][1:][np.diff(sg)!=0][:6], "int xi Im g:",np.sum((xx*q)[1:]*np.diff(xx)),"int |.|",np.sum(abs(xx*q)[1:]*np.diff(xx)))
    # L=4 sweep. h = h0 + A h1
    a0,b0=fam4(0.); a1,b1=fam4(1.); a1-=a0; b1=b1-b0
    h0=gcut(xi,a0,b0); h1=gcut(xi,a1,b1)
    q=(h0*np.conj(h1)).imag; idx=np.where(np.diff(np.sign(q))!=0)[0]
    cr=[]
    for i in idx:
        f=q[i]/(q[i]-q[i+1]); x=xi[i]+f*(xi[i+1]-xi[i]); A=-(gcut(np.array([x]),a0,b0)/gcut(np.array([x]),a1,b1))[0]
        if abs(A.imag)<1e-4*max(1,abs(A)): cr.append((A.real,x))
    print("L=4 critical A=sqrt6 a (A, xi):",sorted(cr)[:30])
    c=[-1e5]+sorted({x[0] for x in cr if abs(x[0])<1e5}|{0.})+[1e5]
    for lo,hi in zip(c[:-1],c[1:]):
        if hi-lo<1e-7: continue
        mid=(lo+hi)/2 if lo>-1e4 and hi<1e4 else (hi*2-1 if lo<=-1e4 else lo*2+1)
        print("  A in (%.5g,%.5g): N=%s"%(lo,hi,np.round(count(*fam4(mid)),4)))
    for A in (-1e4,-1e3,-100,-20,-10,-5,-3,-1,-.1,-.01,-.001,-1e-4): print("  spot A=",A,np.round(count(*fam4(A)),4))
