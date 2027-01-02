from eng import *
import pickle
from collections import Counter
out,ev,od=pickle.load(open('A.pkl','rb')); B,D=out[12]; Kp=pickle.load(open('ker.pkl','rb'))
fam=lambda m:' '.join(f'{g}{n}' for g,n in sorted(Counter(x.rstrip('0123456789') for x in nm(m)).items()))
res=lambda p:{m:c for m,c in p.items() if not any(n[0] in 'ypqC' for n in nm(m))}
R=[r for r in map(res,Kp) if r]; I=[r for r in map(res,D[-1]) if r]
fams=sorted({fam(m) for p in R+I for m in p},key=lambda f:(-( 's' in f),-('l' in f),-len(f),f))
print(fams)
# eliminate image wrt ordered monomials: row reduce (rational) image then kernel
mons=sorted({m for p in R+I for m in p},key=lambda m:(fams.index(fam(m)),m)); ix={m:i for i,m in enumerate(mons)}
rows=[]
def reduce(p,rows):
    p=dict(p)
    for lead,r in rows:
        if lead in p:
            c=Fraction(p[lead])/r[lead]
            p=add(p,sc(-c,r))
    return p
def insert(p,rows):
    p=reduce(p,rows)
    if not p: return None
    lead=min(p,key=lambda m:ix[m])
    for k,(l,r) in enumerate(rows):
        if lead in r: rows[k]=(l,add(r,sc(-Fraction(r[lead])/p[lead],p)))
    rows.append((lead,p)); return p
for p in I: insert(p,rows)
print('image rank',len(rows)); new=[]
irows=list(rows); r2=[]
for p in R:
    q=reduce(p,irows); q2=insert(q,r2)
for k,(l,p) in enumerate(r2):
    p=reduce(p,irows); new.append(p); print('CLASS',k,len(p),dict(Counter(fam(m) for m in p)))
pickle.dump(new,open('newcls.pkl','wb'))
for p in new:
    seen=set()
    for m,c in sorted(p.items(),key=lambda t:fam(t[0])):
        f=fam(m)
        if sum(1 for s in seen if s[0]==f)<6: seen.add((f,m)); print('  ',c,name(m))
