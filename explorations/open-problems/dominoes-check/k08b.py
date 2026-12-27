import resource; resource.setrlimit(resource.RLIMIT_AS,(1200*2**20,)*2)
from k08 import *
import k08; k08.TL=600
for n in (7,9):
    ps=['r%d'%i for i in range(n)]+['O']; b=lambda i,k:frozenset(ps[(i+j)%n] for j in range(k))
    print('dihedral',n,decide({b(i,(n+1)//2):1 for i in range(n)},{**{b(i,(n-1)//2):1 for i in range(n)},b(0,n):1},ps),flush=True)
for chi in ((0,0,3),(1,1,2),(2,2,1),(3,3,0),(-1,-1,4),(0,0,4)):
    for pur in 'c':
        L,R,ps=gen(3,3,1,chi,pur)
        print('(3,3;1) chi(A,B,C)=',chi,decide(L,R,ps),flush=True)
