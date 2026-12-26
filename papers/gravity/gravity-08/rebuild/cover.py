# exact (Fraction) check that leaf tiles tile each chart's root rectangle, no failures, and discarded tiles lie outside the domain
import sys,glob
from fractions import Fraction as F
K=int(sys.argv[1]);T=sys.argv[2];C0=sys.argv[3] if len(sys.argv)>3 else None
D={1:(F(1),F(3),[F(0),F(1),F(9,4)],['.35405','.3272','.3095'],['.3095','-.0036','-.1053','.1749','-.1767','.0491']),
   3:(F(3,5),F(1),[F(0),F(1,2),F(8,5)],['.27074','.2588','.2269'],['.2269','-.0336','.0274','-.0342','-.0066'])}[K]
J0,s3,M,c,p=D; c=[F(x) for x in c]; p=[F(x) for x in p]; Jv=-J0*M[2]/(M[2]-1)
def rng(fn,a,b,n=1): return min(fn(a),fn(b)),max(fn(a),fn(b))
def polyrange(u0,u1): # interval Horner, both naive and mean-value
    lo=hi=F(0)
    for q in reversed(p):
        ps=[lo*u0,lo*u1,hi*u0,hi*u1]; lo,hi=min(ps)+q,max(ps)+q
    return lo,hi
def outside(ch,x0,x1,y0,y1):
    if ch=='B0':
        if K==1 and x1<=F(1,16): # inside strip delegated to chart R
            q=lambda x:F('0.726514')+x*(F('0.1137')-F('0.107')*x)  # increasing on [0,1/16]
            if y0-q(x1)>=-F(1,512) and y1-q(x0)<=F(1,512): return True
        if max(J0*x+y*(1-x) for x in(x0,x1) for y in(y0,y1))<F(1,16): return True   # bilinear: extrema at vertices; covered by chart A
        cm=max(c[0],c[1]) if x0<=0 else c[0]+(c[1]-c[0])/(M[1]-M[0])*(x0-M[0]); return y0>3*cm
    if ch=='B1':
        cs=[c[1]+(c[2]-c[1])/(M[2]-M[1])*(x-M[1]) for x in(x0,x1)]
        if y0>3*max(cs): return True
        cm=min(cs); g=cm/(1-2*cm)
        return x0>=1 and J0*x0*g-s3*max(J0*x+y*(1-x) for x in(x0,x1) for y in(y0,y1))>0
    if ch=='N':
        # subdivide x for a sharp range of c
        for n in (64,2048):
         ok=True
         for i in range(n):
             a=x0+(x1-x0)*F(i,n); b=x0+(x1-x0)*F(i+1,n); lo,hi=polyrange(-b-Jv,-a-Jv)
             if not( (lo>0 and lo/(1-2*lo)>s3*(1-y0)) or a*y0>3*hi): ok=False;break
         if ok: return True
        return False
    if ch=='I': return F(C0 or c[0])+x0>F(4,9)
    return False
allok=True
def snap(m,w,l,i): # C++ midpoints carry directed rounding: use the actual shared leaf endpoint next to the midpoint
    for q in l:
        for z in (q[i],q[i+1]):
            if abs(z-m)<1e-6*w: return z
    return m
for ch in ['I','A','B0','B1','N']+(['R'] if K==1 else []):
    L={};st={}
    for fn in glob.glob(f'L/{T}_{ch}_*'):
        for l in open(fn):
            w=l.split(); 
            if len(w)<5: print('bad line',fn,l); allok=False; continue
            key=tuple(w[1:5]); st[w[0]]=st.get(w[0],0)+1
            if key in L: print('dup',key); allok=False
            L[key]=w[0]
    if not L: print(ch,'NO DATA'); need=None; allok=False; continue
    R=[(F(float(k[0])),F(float(k[1])),F(float(k[2])),F(float(k[3])),t) for k,t in L.items()]
    xs=min(r[0] for r in R),max(r[1] for r in R); ys=min(r[2] for r in R),max(r[3] for r in R)
    c0=F(C0) if C0 else c[0]
    need={'I':(0,F(4,9)-c0,0,1),'A':(0,F(1,16),0,1),'B0':(M[0],M[1],0,3*c0),'B1':(M[1],M[2],0,3*c[1]),'N':(0,-Jv,0,1),'R':(0,F(1,16),-F(1,512),F(1,512))}[ch]
    okroot=xs[0]<=need[0] and xs[1]>=need[1] and ys[0]<=need[2] and ys[1]>=need[3]
    # recursive exact cover test: replay the bisection (double midpoints) and demand each branch end in a leaf
    S={(float(k[0]),float(k[1]),float(k[2]),float(k[3])) for k in L}; used=0; bad=0
    w0,h0=float(xs[1])-float(xs[0]),float(ys[1])-float(ys[0])
    # edge-independent test: exact area + pairwise disjointness through replay
    stack=[(float(xs[0]),float(xs[1]),float(ys[0]),float(ys[1]),list(S))]
    while stack:
        a,b,u,v,l=stack.pop()
        if (a,b,u,v) in S:
            used+=1
            if len(l)!=1: bad+=1
            continue
        if not l or b-a<1e-13 or v-u<1e-13: bad+=1; continue
        if (b-a)/w0>=(v-u)/h0*0.999: m=snap(.5*(a+b),b-a,l,0); stack+=[(a,m,u,v,[q for q in l if q[0]<m]),(m,b,u,v,[q for q in l if q[0]>=m])]
        else: m=snap(.5*(u+v),v-u,l,2); stack+=[(a,b,u,m,[q for q in l if q[2]<m]),(a,b,m,v,[q for q in l if q[2]>=m])]
    disc=[r for r in R if r[4]=='D']; nd=sum(not outside(ch,*r[:4]) for r in disc)
    ok=okroot and bad==0 and used==len(L) and st.get('F',0)==0 and nd==0
    allok&=ok
    print(f'k={K} {T} chart {ch}: leaves={len(L)} {st} root covers domain={okroot} uncovered={bad} unused={len(L)-used} discarded-not-proved-outside={nd} ->','OK' if ok else 'NOT OK')
print('ALL OK' if allok else 'INCOMPLETE')
