"""Cyclic check values. Untwisted: multiplicities in the 14 (vectors) and 14' (hypers) of USp(6).
Twisted: Z2 and Z4 on Gamma^{4,4}(D4)+U with and without the order-2 circle shift."""
from test_frames import *
def reps(su2,r1,r2):
    """angles: susy side SU(2) angle, other side rotation angles r1,r2"""
    w=[F(su2),F(r1)/2+F(r2)/2,F(r1)/2-F(r2)/2]; six=w+[-x for x in w]
    l2=[six[a]+six[b] for a in range(6) for b in range(a)]; l3=[six[a]+six[b]+six[c] for a in range(6) for b in range(a) for c in range(b)]
    z=lambda L:sum(isint(x) for x in L)
    return z(l2)-1, z(l3)-z(six)
Q=lambda a,b:F(a,b)
for name,a,want in (('order 12',(Q(1,4),Q(1,6),Q(1,2)),2),('order 12',(Q(1,4),0,Q(2,3)),4),('order 6',(Q(1,3),1,0),6),('order 4',(Q(1,4),Q(1,2),0),8),('order 2',(Q(1,2),1,0),14)):
    print(name,'untwisted (n_V,n_H)=',reps(*a),'published n_V',want)
s=Setup(*FR['5d-111']); k,i,j=next(s.lifts()); h,z,q=F(1,2),F(0),F(1,4)
def cyc(g,n,bl,br,axs):
    sec={}; tot=np.zeros(2,complex); S=Sector(s.L,g,bl,br,n)
    if not s.levelmatch(S): return 'level matching fails'
    for a in range(1,n):
        for b in range(n):
            if n==4 and a==2 and b%2==0: SS=S2;t=s.count(SS,1,b//2,[0,1,2])
            else: t=s.count(S,a,b,axs)
            tot+=np.array(t)
    return 'twisted n_H=%.3f n_V=%.3f'%tuple((tot/n/4).real)
u=[F(0)]*s.N
for sh in (0,1):
    d=u[:]; d[0]=F(sh,2); T=El(s.L,(i*i*i*i).M,d); m=T*(i*i); 
    print('Z2 shift',sh,cyc(m,2,[h,-h,z,z],[F(1),z,z,z],[0,1,2]))
    d=u[:]; d[0]=F(sh,4); T=El(s.L,(i*i*i*i).M,d); g=T*i
    S2=Sector(s.L,g*g,[h,-h,z,z],[F(1),z,z,z],2 if not sh else 2)
    print('Z4 shift',sh,cyc(g,4,[q,-q,z,z],[h,z,z,z],[0]))
