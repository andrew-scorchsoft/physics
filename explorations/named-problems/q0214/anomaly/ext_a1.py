"""Ext over A(1) for twisted spin bordism (MSpin=ko below dim 8). Prints generators and h0,h1 links.
Checks: ko_*(pt) twisted by nothing; Spin-SU(2) (BSO3 twisted) must give 0-7: Z,0,0,0,Z^2,Z2^2,Z2^2,0."""
import itertools,sys
# A(1) basis words in a=Sq1,b=Sq2: 0:1 1:a 2:b 3:ab 4:ba 5:aba=bb 6:bab 7:abab
DEG=[0,1,2,3,3,4,5,6]
LA={0:1,2:3,4:5,6:7}; LB={0:2,1:4,2:5,3:6,5:7}
class Mod:  # graded; vectors are int bitmasks per degree
    def __init__(s,dim,sq1,sq2): s.dim,s.s1,s.s2=dim,sq1,sq2  # sq[d]=list of images
def app(L,v):
    r=0;i=0
    while v:
        if v&1: r^=L[i]
        v>>=1;i+=1
    return r
def poly_module(n,rel_deg,maxd,sqU):
    pass
def ext(M,N,smax):
    """M: Mod known through degree N. returns gens per s and links"""
    K=M; out=[];links=[]
    prev=None
    for s in range(smax+1):
        gens=[] # (deg, vector in K_deg)
        # free module F: list of gens; map to K
        img={d:{} for d in range(N+1)} # pivot->(vec,preimage)
        F={d:[] for d in range(N+1)} # basis (gen,word)
        maps={d:[] for d in range(N+1)}
        ker={d:[] for d in range(N+1)}
        words={}
        def reduce(d,v,p):
            while v:
                h=v.bit_length()-1
                if h in img[d]: v^=img[d][h][0];p^=img[d][h][1]
                else: return v,p
            return 0,p
        def add_basis(d,g,w,v):
            i=len(F[d]);F[d].append((g,w));maps[d].append(v)
            r,p=reduce(d,v,1<<i)
            if r: img[d][r.bit_length()-1]=(r,p)
            else: ker[d].append(p)
        for d in range(N+1):
            # existing gens' words of degree d
            for g,(gd,gv) in enumerate(gens):
                for w in range(1,8):
                    if gd+DEG[w]==d:
                        if w in LA.values():
                            u=[k for k in LA if LA[k]==w][0]; v=app(K.s1[d-1],words[(g,u)]) 
                        else:
                            u=[k for k in LB if LB[k]==w][0]; v=app(K.s2[d-2],words[(g,u)])
                        words[(g,w)]=v; add_basis(d,g,w,v)
            for i in range(K.dim[d]):
                r,_=reduce(d,1<<i,0)
                if r:
                    g=len(gens);gens.append((d,1<<i));words[(g,0)]=1<<i;add_basis(d,g,0,1<<i)
        out.append([g[0]-s for g in gens])
        if prev is not None:
            Fp,Kp=prev;l=[]
            for g,(gd,gv) in enumerate(gens):
                # gv indexes kernel basis vector of previous F
                kv=0
                for i in range(K.dim[gd]):
                    if gv>>i&1: kv^=Kp[gd][i]
                for i,(gg,w) in enumerate(Fp[gd]):
                    if kv>>i&1 and w in(1,2): l.append((gg,g,{1:'h0',2:'h1'}[w]))
            links.append(l)
        # kernel module
        idx={d:{b:i for i,b in enumerate(F[d])} for d in F}
        def act(d,v,L,deg):
            r=0
            if d+deg>N: return None
            for i,(g,w) in enumerate(F[d]):
                if v>>i&1 and w in L: r^=1<<idx[d+deg][(g,L[w])]
            return r
        # coordinates wrt kernel basis: gaussian elimination
        kb={}
        for d in range(N+1):
            piv={}
            for i,v in enumerate(ker[d]):
                c=1<<i
                while v:
                    h=v.bit_length()-1
                    if h in piv: v^=piv[h][0];c^=piv[h][1]
                    else: piv[h]=(v,c);break
            kb[d]=piv
        def coord(d,v):
            c=0
            while v:
                h=v.bit_length()-1; v^=kb[d][h][0];c^=kb[d][h][1]
            return c
        s1=[[coord(d+1,act(d,v,LA,1)) for v in ker[d]] if d+1<=N else [] for d in range(N+1)]
        s2=[[coord(d+2,act(d,v,LB,2)) for v in ker[d]] if d+2<=N else [] for d in range(N+1)]
        prev=(F,ker); K=Mod([len(ker[d]) for d in range(N+1)],s1,s2)
    return out,links
# polynomial cohomology with twist: classes f*U, Sq1U=w1U,Sq2U=w2U
def pmul(p,q):
    r=set()
    for x in p:
        for y in q: r^={tuple(i+j for i,j in zip(x,y))}
    return r
def build(degs,sqgen1,sqgen2,w1,w2,N,quot=None):
    n=len(degs)
    mons={d:[] for d in range(N+3)}
    def rec(i,rem,cur):
        if i==n: mons[N+2-rem].append(tuple(cur)); return
        for e in range(rem//degs[i]+1): rec(i+1,rem-e*degs[i],cur+[e])
    rec(0,N+2,[])
    one=tuple([0]*n)
    cache={}
    def sq(m):  # returns Sq1,Sq2 of monomial
        if m==one: return set(),set()
        if m in cache: return cache[m]
        i=next(k for k in range(n) if m[k]); g=tuple(1 if k==i else 0 for k in range(n)); r=tuple(a-b for a,b in zip(m,g))
        a1,a2=sqgen1[i],sqgen2[i]; b1,b2=sq(r)
        s1=pmul(a1,{r})^pmul({g},b1); s2=pmul(a2,{r})^pmul(a1,b1)^pmul({g},b2)
        cache[m]=(s1,s2);return s1,s2
    idx={d:{m:i for i,m in enumerate(mons[d])} for d in mons}
    vec=lambda d,p: sum(1<<idx[d][m] for m in p)
    S1,S2=[],[]
    for d in range(N+1):
        l1,l2=[],[]
        for m in mons[d]:
            s1,s2=sq(m)
            l1.append(vec(d+1,s1^pmul(w1,{m}))); l2.append(vec(d+2,s2^pmul(w1,s1)^pmul(w2,{m})))
        S1.append(l1);S2.append(l2)
    return Mod([len(mons[d]) for d in range(N+1)],S1,S2)
def show(name,M,N,smax=7,top=7):
    out,links=ext(M,N,smax)
    print("==",name)
    for s,o in enumerate(out):
        print(" s=%d stems:"%s,[ (g,x) for g,x in enumerate(o) if x<=top])
    for s,l in enumerate(links):
        ll=[(a,b,h) for a,b,h in l if out[s][a]<=top]
        if ll: print("  links s=%d->%d"%(s,s+1),["%s:%d(stem%d)->%d"%(h,a,out[s][a],b) for a,b,h in ll])
if __name__=="__main__":
    N=17
    e=lambda *t:{tuple(t)}
    show("Spin-SU(2): BSO3, w2 twist",build([2,3],[e(0,1),set()],[e(2,0),e(1,1)],set(),e(1,0),N),N)
    # V4: a,b ; w2=a^2+ab+b^2
    sg1=[e(2,0),e(0,2)];sg2=[set(),set()]
    show("Spin x_Z2 Q8 : BV4, w2=a2+ab+b2",build([1,1],sg1,sg2,set(),{(2,0),(1,1),(0,2)},N),N)
