# own rigorous rebuild: power series with majorant tail on [0,.3], arb Taylor ODE beyond
from flint import arb, arb_series, ctx, fmpq
import sys
ctx.prec=200
def q(a,b=1): return arb(fmpq(a,b))
def ball(m,r): return m+arb(0,1)*r
# e=sum e_n v^n ; (2n+5)e_n = -e_{n-1} + (n+3)/2 * S_{n-1};  |e_n|<=A(rho)/rho^n
NT=90
e=[q(3,5)]
for n in range(1,NT):
    S=sum((e[i]*e[n-1-i] for i in range(n)),arb(0)); e.append((-e[n-1]+S*q(n+3,2))/(2*n+5))
rho=q(4,5); k=q(2,7)
# majorant a = 3/5 + v(a/7 + 2/7 a^2): coefficients (n+3)/(4n+10)<=2/7, 1/(2n+5)<=1/7
disc=(1-rho/7)**2-4*k*rho*q(3,5); assert disc>0
A=((1-rho/7)-disc.sqrt())/(2*k*rho)
for n in range(NT): assert abs(e[n])*rho**n<=A
def e_ser0(vb,L):  # Taylor coefs of e about ball vb, |vb|<=.35
    x=abs(vb)/rho; assert x<q(1,2)
    out=[]
    for j in range(L):
        s=arb(0); b=1
        for n in range(NT-1,j-1,-1):
            b=1
            for t in range(j): b=b*(n-t)//(t+1)
            s=s*vb+e[n]*b
        # tail sum_{n>=NT} C(n,j) x^(n-j) A/rho^j <= A/rho^j * C(NT,j)x^(NT-j)/(1-2x*..)
        b=1
        for t in range(j): b=b*(NT-t)//(t+1)
        g=x*NT/(NT-j) if j else x   # ratio C(n+1,j)/C(n,j)=(n+1)/(n+1-j)
        g=x*(NT+1)/(NT+1-j); assert g<1
        T=A/rho**j*b*x**(NT-j)/(1-g)
        out.append(s+ball(arb(0),T))
    return out
def U_from_e(vb,L):
    es=e_ser0(vb,L); u=[3-vb*es[0]]
    for j in range(1,L): u.append(-(vb*es[j]+es[j-1]))
    return u
def U_ser(vb,Ub,L):  # regular ODE U'=U(3-v-U)/(v(U-1))
    u=[Ub]
    for j in range(1,L):
        ctx.cap=j+1
        us=arb_series(u,prec=j); vs=arb_series([vb,1],prec=j)
        r=us*(3-vs-us)/(vs*(us-1))
        u.append(r[j-1]/j)
    return u
Hc=[q(55181,10000),-q(39658,10000),q(9915,10000),-q(2063,10000),q(366,10000)]
def Hf(x): 
    s=arb_series([0],prec=5)
    for a in reversed(Hc): s=s*x+a
    return s
ZERO=False
def L0ser(vb,u,L=3):
    # returns series of L0 (len L-1), cond ii, H, needs u len L+? 
    ctx.cap=8
    vs=arb_series([vb,1],prec=len(u)); us=arb_series(u,prec=len(u))
    H=Hf(vs); c=(2*us-vs)/H
    if ZERO: c=c*0
    B0=us*(2*us-vs)/(us-1)
    d=lambda s: s.derivative()
    Bp,Up,cp=d(B0),d(us),d(c)
    ob=B0/us
    L0=-vs*Bp-vs*c*Up+vs*cp*(us-1)-c*(3+vs+us)-B0-4*vs+ob*ob+2*c*ob
    ii=(c+ob)*(c+ob)/us-vs*cp
    return L0,ii,H
mins=[1e9]*4
def check(lo,hi,uc,um,near0):
    vb=lo.union(hi); vm=(lo+hi)/2; r=(hi-lo)/2
    L,ii,H=L0ser(vb,uc)
    if near0: val=L[1]          # L0(0)=0 separately
    else:
        Lm,_,_=L0ser(vm,um); val=(Lm[0]+ball(arb(0),abs(L[1])*r))/vb
        # tighter ii too
        im=L0ser(vm,um)[1]; 
    i2=ii[0] if near0 else im[0]+ball(arb(0),abs(ii[1])*r)
    ok=(val>0) and (i2>0) and (H[0]>0) and (uc[0]>1)
    for k,z in enumerate((val,i2,H[0],uc[0]-1)): mins[k]=min(mins[k],float(z.lower()))
    return ok
def main():
    # part A
    L,_,_=L0ser(arb(0),U_from_e(arb(0),4)); print('L0(0)',L[0], 'L0/v at 0',L[1])
    bad=[]; edges=[fmpq(0),fmpq(1,1000)]
    edges=[fmpq(0),fmpq(1,1000)]+[fmpq(k,20000) for k in range(21,6001)]
    n=len(edges)-1; mins[:]=[1e9]*4
    for i in range(n):
        lo=arb(edges[i]); hi=arb(edges[i+1])
        nz = i==0
        vb=lo.union(hi) if not nz else arb(0).union(hi)
        lo2=arb(0) if nz else lo
        if not check(lo2,hi,U_from_e(vb,4),U_from_e((lo+hi)/2,4),nz): bad.append(i)
    print('A bad',len(bad),bad[:5],'mins L0/v, ii, H, U-1',mins)
    # part B: cells h=1/2000 from .3 to 2.436
    mins[:]=[1e9]*4; v=q(3,10); U=U_from_e(v,1)[0]; h=q(1,2000); P=12; bad=[]; sgn=None
    steps=4272
    for i in range(steps):
        # a priori enclosure of U on [v,v+h]
        vb=q(3*200+i,2000).union(q(3*200+i+1,2000)); v=q(600+i,2000)
        W=ball(U,arb(0.01))
        for it in range(3):
            s=U_ser(vb,W,2)[1]; new=U+s*arb(0).union(h)
            assert W.contains(new), i
            W=new
        co=U_ser(v,U,P); rem=U_ser(vb,W,P+1)[P]
        T=lambda t: sum((co[j]*t**j for j in range(P)),arb(0))+rem*t**P
        Um=T(h/2); U1=T(h)
        if not check(v,q(601+i,2000),U_ser(vb,W,4),U_ser(v+h/2,Um,4),False): bad.append(i)
        g0=2*U-v; g1=2*U1-q(601+i,2000)
        if g0>0 and g1<0: sgn=(float(v.mid()),i); t=g0/(g0-g1)*h; print('v* in',float(v.mid()),float((v+h).mid()),'approx',float((v+t).mid()))
        U=U1
    print('B bad',len(bad),bad[:5],'mins',mins,'U(2.436)',U)
main()
ZERO=True; mins=[1e9]*4; print('control c=0'); main()
