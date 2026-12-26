# exact rational coverage replay for one cap: python3 cover5.py <s>
import sys,glob,os
from fractions import Fraction as F
s=sys.argv[1]; t=open(f'par/g{s}.par').read().split(); n=int(t[7]); f=[F(x) for x in t]
S,J0=f[0],f[2]; s3lo=3*S; s3hi=3*(S+F(1,10**9)); M=[F(0),f[3],f[4]]; c=[f[1],f[5],f[6]]; p=f[8:8+n]; Jv=-J0*M[2]/(M[2]-1)
strip=None
if glob.glob(f'G/{s}_S_*'):
    q=[F(x) for x in open(f'par/s{s}.strip').read().split()]; strip=(F(float(q[0])),F(float(q[1])),q[2:]) # as the doubles used by the C++
# structural assumptions used in the hand argument
assert F(1,16)/J0<M[1]<=1<M[2] and J0>F(1,16) and p[0]==c[2] and c[0]>c[1]>c[2] and max(c)/(1-2*max(c))<s3lo and 3*c[0]<=F(17,16) and S<=1
def horner(p,u0,u1):
    lo=hi=F(0)
    for q in reversed(p):
        ps=[lo*u0,lo*u1,hi*u0,hi*u1]; lo,hi=min(ps)+q,max(ps)+q
    return lo,hi
def sub(fn,a,b):
    for m in (1,16,256,2048):
        if all(fn(a+(b-a)*F(i,m),a+(b-a)*F(i+1,m)) for i in range(m)): return True
    return False
def outside(ch,x0,x1,y0,y1):
    if ch in('B0','B1'):
        i=0 if ch=='B0' else 1; cs=[c[i]+(c[i+1]-c[i])/(M[i+1]-M[i])*(x-M[i]) for x in(x0,x1)]
        D=max(J0*x+y*(1-x) for x in(x0,x1) for y in(y0,y1))
        if ch=='B0' and D<F(1,16) and x1<F(9,10): return True
        if y0>3*max(cs): return True
        cm=min(cs); return x0>=1 and J0*x0*cm/(1-2*cm)>s3hi*D
    if ch=='I': return c[0]+x0>F(4,9)
    if ch=='N':
        def o(a,b):
            lo,hi=horner(p,-b-Jv,-a-Jv); return (lo>0 and 2*hi<1 and hi/(1-2*hi)<s3lo and lo/(1-2*lo)>s3hi*(1-y0)) or a*y0>3*hi
        def st(a,b):
            lo,hi=horner(strip[2],a,b); return y0-hi>=-strip[1] and y1-lo<=strip[1]
        return sub(o,x0,x1) or bool(strip and x0>=0 and x1<=strip[0] and sub(st,x0,x1))
    if ch=='S':
        def o(a,b):
            lo,hi=horner(p,-b-Jv,-a-Jv); ql,qh=horner(strip[2],a,b); th=ql+y0
            return (lo>0 and 2*hi<1 and hi/(1-2*hi)<s3lo and lo/(1-2*lo)>s3hi*(1-th)) or a*th>3*hi
        return sub(o,x0,x1)
    return False
def snap(m,w,l,i):
    for q in l:
        for z in (q[i],q[i+1]):
            if abs(z-m)<1e-6*w: return z
    return m
allok=True; tot=0
for ch in ['I','A','B0','B1','N']+(['S'] if strip else []):
    L={};bad=0
    for fn in glob.glob(f'G/{s}_{ch}_*'):
        for l in open(fn):
            w=l.split()
            if len(w)<5 or tuple(w[1:5]) in L: bad+=1; continue
            L[tuple(w[1:5])]=w[0]
    if not L: print(s,ch,'NO DATA'); allok=False; continue
    Sx={tuple(map(float,k)):v for k,v in L.items()}
    xs=min(k[0] for k in Sx),max(k[1] for k in Sx); ys=min(k[2] for k in Sx),max(k[3] for k in Sx)
    need={'I':(0,F(4,9)-c[0],0,1),'A':(0,F(1,16),0,1),'B0':(M[0],M[1],0,3*c[0]),'B1':(M[1],M[2],0,3*c[1]),'N':(0,-Jv,0,1)}
    if strip: need['S']=(0,strip[0],-strip[1],strip[1])
    r=need[ch]; okroot=F(xs[0])<=r[0] and F(xs[1])>=r[1] and F(ys[0])<=r[2] and F(ys[1])>=r[3]
    w0,h0=xs[1]-xs[0],ys[1]-ys[0]; used=0; st=[(xs[0],xs[1],ys[0],ys[1],list(Sx))]
    while st:
        a,b,u,v,l=st.pop()
        if (a,b,u,v) in Sx: used+=1; bad+=len(l)!=1; continue
        if not l or b-a<1e-13 or v-u<1e-13: bad+=1; continue
        if (b-a)/w0>=(v-u)/h0*0.999: m=snap(.5*(a+b),b-a,l,0); st+=[(a,m,u,v,[q for q in l if q[0]<m]),(m,b,u,v,[q for q in l if q[0]>=m])]
        else: m=snap(.5*(u+v),v-u,l,2); st+=[(a,b,u,m,[q for q in l if q[2]<m]),(a,b,m,v,[q for q in l if q[2]>=m])]
    nf=sum(v=='F' for v in Sx.values()); nd=sum(1 for k,v in Sx.items() if v=='D'); bd=sum(1 for k,v in Sx.items() if v=='D' and not outside(ch,*map(F,k)))
    ok=okroot and bad==0 and used==len(Sx) and nf==0 and bd==0; allok&=ok; tot+=len(Sx)
    print(f'{s} {ch}: leaves={len(Sx)} discarded={nd} failed={nf} root={okroot} uncovered={bad} unused={len(Sx)-used} bad-discards={bd}','OK' if ok else 'NOT OK')
print(f'CAP {s} C0={t[1]} tiles={tot}','ALL OK' if allok else 'INCOMPLETE')
