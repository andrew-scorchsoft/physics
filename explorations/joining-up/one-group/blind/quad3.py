from quad2 import N
import itertools
b={}
for t in itertools.product(range(6),repeat=4):
    if sum(t)==0 or sum(t)>7: continue
    m,mp,k,kp=t
    for p in range(-(m+mp),60):
        for q in range(-(k+kp),60):
            r=N(*t,p,q)
            if r and 0<r[0]<=6 and (r[0] not in b or r[1]<b[r[0]][0]): b[r[0]]=(r[1],t,p,q)
print("smallest n found for each N0:",b)
