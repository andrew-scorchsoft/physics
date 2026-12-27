"""As survey.py, but fermions may also sit in whole-number-spin multiplets (even rank).
Only rule kept: every gauge boson has whole-number spin (V has only half-integer spin).
Self-conjugate multiplets are allowed as single hermitian copies.   python all_ranks.py 4"""
import sys
import lattice as L
from survey import T
orig=L.build
def build(V,ranks,seeds=(1,),big=900,use_anom=True):
    n,ms,rows=orig(V,ranks,seeds=seeds,big=big,use_anom=use_anom)
    sc=[i for i,(v,vd,w,wd) in enumerate(ms) if v==w and vd==wd]
    out=[]
    for r in rows:
        r=list(r)
        for i in sc: assert r[i]%2==0; r[i]//=2
        out.append(tuple(r))
    return n,ms,out
L.build=build
top=int(sys.argv[1]) if len(sys.argv)>1 else 4
for nm,V in T.items():
    n,cnt,r,g=L.minimal(V,range(1,top+1),seeds=(1,))
    print(f'{nm:42s} n={n:3d} multiplets={cnt:4d} smallest N = {g}',flush=True)
# parity of the cubic index of every even-rank product, n even
bad=0;tot=0
for n in range(8,42,2):
    for r in (2,4,6):
        for m in L.monos(r):
            a=L.anomaly(m,n)
            if m[0]==m[2] and m[1]==m[3]: assert a%2==0; a//=2
            tot+=1; bad+=a%2
print('even-rank products with odd cubic index:',bad,'of',tot)
