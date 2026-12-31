"""kernel dimension of the cubic identity sum_i rho_i ^ M_i=0 for coefficient vectors c, mod p."""
import numpy as np, sys, itertools
from collections import defaultdict
from model import *
import flint
def rows(c):
    r=defaultdict(dict)
    # unknown rho[i,al]; bilinear of block: coefficient M_i[f,g]
    for cc,b in zip(c,BL):
        for (i,f,g),v in b.items():
            if f<g:
                for al in range(nf):
                    if al in (f,g): continue
                    t=tuple(sorted((al,f,g))); s=1 if al<f or al>g else -1
                    k=i*nf+al; r[t][k]=r[t].get(k,0)+s*cc*v
    return r
def rank_sparse(rws,p):
    """sparse gaussian elimination, dict rows"""
    piv={}
    for row in sorted(rws,key=len):
        row={k:v%p for k,v in row.items() if v%p}
        while row:
            k=min(row)
            if k in piv:
                q=piv[k]; f=row[k]
                for kk,vv in q.items():
                    n=(row.get(kk,0)-f*vv)%p
                    if n: row[kk]=n
                    else: row.pop(kk,None)
            else:
                iv=pow(row[k],-1,p); piv[k]={kk:vv*iv%p for kk,vv in row.items()}; break
    return piv
def nullity(c,p):
    return nb*nf-len(rank_sparse(rows(c).values(),p))
if __name__=="__main__":
    p=1000003
    print("bosonic pieces",[len(v) for v in VV])
    for c in [(1,)*6,(-1,1,1,1,1,1),(1,-1,1,1,1,1)]: print(c,nullity(c,p),flush=True)
