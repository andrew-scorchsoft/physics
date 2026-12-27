"""SL(n,R), SL(n/2,H): V=(2,1)W+(1,2)Wbar, tr_W k=0, tr_W k^3 != 0, A3(T)=0.
Necessary conditions at order 7 and 9 near the identity:
 (5) rho F5 = t5-(10/3d) t2 t3 ;  (7) rho F7 = x t7+7(1-x)/d t2t5-(7x/3d) t3t4-(168x+840(1-x))/(36 d^2) t3 t2^2  for some x.
Scan of W."""
import numpy as np, itertools, sys
from fractions import Fraction as Fr
from core import *
rng=np.random.default_rng(3); NP=9
su5=[]
for _ in range(NP):
    c=rng.integers(-3,4,2); c1,c2=map(int,c); w=int(rng.integers(1,4)); y=int(rng.integers(1,4))
    su5.append((c1,c2,w,y))
def ev(ws,pt):  # value of weight (Dynkin c1,c2; w; y) with colour cartan h1=c1.. on integer points
    return [a*pt[0]+b*pt[1]+w*pt[2]+y*pt[3] for a,b,w,y in ws]
def ps(ws): return [[sum(v**k for v in ev(ws,pt)) for k in range(8)] for pt in su5]
def weights_tensor(A,B): return [tuple(x+y for x,y in zip(a,b)) for a in A for b in B]
def sym2(A): return [tuple(x+y for x,y in zip(A[i],A[j])) for i in range(len(A)) for j in range(i,len(A))]
def wedge2(A): return [tuple(x+y for x,y in zip(A[i],A[j])) for i in range(len(A)) for j in range(i+1,len(A))]
F=ps(FAM)
def check(t,d):
    # t[pt][k]
    r=None; 
    for i in range(NP):
        l=F[i][5]; q=t[i][5]-Fr(10,3*d)*t[i][2]*t[i][3]
        if l==0:
            if q!=0: return None
            continue
        z=q/l
        if r is None: r=z
        elif r!=z: return None
    if not r: return None
    # degree 7 : linear in x
    x=None
    for i in range(NP):
        T=t[i]; c1=T[7]-Fr(7,d)*T[2]*T[5]-Fr(7,3*d)*T[3]*T[4]+Fr(672,36*d*d)*T[3]*T[2]**2
        c0=Fr(7,d)*T[2]*T[5]-Fr(840,36*d*d)*T[3]*T[2]**2
        rhs=r*F[i][7]-c0
        if c1==0:
            if rhs!=0: return (r,None)
            continue
        z=rhs/c1
        if x is None: x=z
        elif x!=z: return (r,None)
    return (r,x)
if __name__=="__main__":
    base={'1':sm(1,1,0),'5':F5,'5b':F5b,'10':F10,'10b':neg(F10),'15':sym2(F5),'15b':neg(sym2(F5)),'24':None}
    ad=weights_tensor(F5,F5b); ad.remove((0,0,0,0)); base['24']=ad
    P={k:ps(v) for k,v in base.items()}; names=['1','5','5b','10','10b','15','15b','24']
    dims=[len(base[k]) for k in names]; hit5=[];hit7=[]
    for m in itertools.product(range(13),range(5),range(5),range(5),range(5),range(3),range(3),range(3)):
        if not (m[1]>=m[2]): continue
        A=m[1]-m[2]+m[3]-m[4]+9*(m[5]-m[6])
        d=sum(a*b for a,b in zip(m,dims)); I=m[1]+m[2]+3*(m[3]+m[4])+7*(m[5]+m[6])+10*m[7]
        if d==0 or A==0: continue
        a=(m[1]-m[2])-11*(m[3]-m[4])+21*(m[5]-m[6]); b=10*(m[3]-m[4])+10*(m[5]-m[6])
        if a==0 or Fr(b)-Fr(10*I*A,3*d)!=-Fr(5*a,6): continue
        t=[[sum(m[i]*P[names[i]][pt][k] for i in range(8)) for k in range(8)] for pt in range(NP)]
        r=check(t,d); hit5.append((m,d,r))
        if r and r[1] is not None: hit7.append((m,4*d,r)); print("order-9 HIT",dict((n,k) for n,k in zip(names,m) if k),"n",4*d,"rho",r[0],"x",r[1],flush=True)
    print("order-7 hits",len(hit5),"order-9 hits",len(hit7)); print(hit5[:5])
