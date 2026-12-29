"""Trace lemma for interacting lattice matter, exact Pauli-string arithmetic on an infinite chain.
P=sum p_x, D=sum x p_x. T=i[D,P]=(i/2)sum (x-y)[p_x,p_y]. Claims: <T,P>=0 for ANY local p;
<i[K,A],H>=-2<A,i[K,H]> when [A,H]=0. <A,B>=normalised trace per site."""
import random
from fractions import Fraction as F
from collections import defaultdict
M={}   # product of Paulis: (a,b)->(phase power of i, c)
for a in range(4):
    for b in range(4):
        if a==0 or b==0: M[a,b]=(0,a+b)
        elif a==b: M[a,b]=(0,0)
        else:
            c=6-a-b; M[a,b]=(1 if (b-a)%3==1 else 3,c)
def comm(p,q,r):
    """-i*... returns coefficients of i[p shifted by r, q], canonical (anchored) strings; real coefficients"""
    out=defaultdict(F)
    for s,u in p.items():
        for t,v in q.items():
            lo=min(r,0); hi=max(r+len(s),len(t)); ph=0; st=[]; anti=0
            for z in range(lo,hi):
                a=s[z-r] if 0<=z-r<len(s) else 0; b=t[z] if 0<=z<len(t) else 0
                e,c=M[a,b]; ph+=e; st.append(c); anti+=(a and b and a!=b)
            if anti%2:                      # [A,B]=2AB, AB = i^ph S with ph odd
                co=2*u*v*(-1 if ph%4==1 else 1)   # i*i=-1, i*(-i)=1
                while st and st[0]==0: st.pop(0)
                while st and st[-1]==0: st.pop()
                out[tuple(st)]+=co
    return {k:v for k,v in out.items() if v}
def add(*l):
    o=defaultdict(F)
    for c,d in l:
        for k,v in d.items(): o[k]+=c*v
    return {k:v for k,v in o.items() if v}
R=4
def total(A,B): return add(*[(1,comm(A,B,r)) for r in range(-R,R+1)])        # i[A,B]
def self_first(p): return add(*[(F(r,2),comm(p,p,r)) for r in range(-R,R+1)]) # i[sum x p_x, P]
def ip(A,B): return sum(v*B.get(k,0) for k,v in A.items())
def first(q,A):
    """i[sum x q_x, A] for [Q,A]=0: use currents. density of i[q_x,A] is sum_y i[q_x,a_y]; need positions."""
    out=defaultdict(F)   # collect i[q_0,A] with positions, first moment: T_tot = - sum_z z*(i[q_0,A])_z after telescoping
    for y in range(-R,R+1):
        for s,u in q.items():
            for t,v in A.items():
                c=comm_pos(s,t,-y); 
                if c: out[c[1]]+=c[0]*u*v
    # i[q_0,A]=sum c_{z,S} S_z, with sum_z c_{z,S}=0; sum_x x S_{z+x} c = sum_w S_w sum_z (w-z)c = -sum_z z c
    tot=defaultdict(F); chk=defaultdict(F)
    for (z,S),c in out.items(): tot[S]-=z*c; chk[S]+=c
    assert all(v==0 for v in chk.values()),"Q and A do not commute"
    return {k:v for k,v in tot.items() if v}
def comm_pos(s,t,r):
    """i[s at 0, t at -r]"""
    y=-r; lo=min(0,y); hi=max(len(s),y+len(t)); ph=0; st=[]; anti=0
    for z in range(lo,hi):
        a=s[z] if 0<=z<len(s) else 0; b=t[z-y] if 0<=z-y<len(t) else 0
        e,c=M[a,b]; ph+=e; st.append(c); anti+=(a and b and a!=b)
    if anti%2==0: return None
    co=2*(-1 if ph%4==1 else 1)
    i=0
    while st[i]==0: i+=1
    while st[-1]==0: st.pop()
    return co,(lo+i,tuple(st[i:]))
random.seed(1)
print("Random local densities, range up to 3: <i[D,P],P>, and |i[D,P]+P|^2/|P|^2 (closure needs 0)")
for n in range(6):
    p={}
    for _ in range(12):
        l=random.choice([1,2,3]); s=[random.randint(0,3) for _ in range(l)]; s[0]=random.randint(1,3); s[-1]=random.randint(1,3)
        p[tuple(s)]=F(random.randint(-5,5) or 1,random.randint(1,4))
    T=self_first(p); m=add((1,T),(1,p)); print("  ",ip(T,p),float(ip(m,m)/ip(p,p)), "nonzero T:",bool(T))
print("Interacting XYZ/XXZ chains: H, J=i[K,H] (conserved), T=i[K,J]. Exact boosts need T=+H")
for Jx,Jy,Jz in ((1,1,0),(1,1,F(1,2)),(1,F(3,4),F(1,3))):
    H={(1,1):F(Jx),(2,2):F(Jy),(3,3):F(Jz)}; H={k:v for k,v in H.items() if v}
    J=self_first(H); T=first(H,J)
    print("  J conserved:",total(J,H)=={}, " <T,H> =",ip(T,H)," -2<J,J> =",-2*ip(J,J)," T longest string:",max(map(len,T)),
          " <i[D_J,J],J> =",ip(self_first(J),J))
