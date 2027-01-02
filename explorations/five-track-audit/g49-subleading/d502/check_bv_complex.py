"""D502 checks: extended master equation, H^0=H^1=0 at relative half order, integrated invariance, countermodels."""
import subprocess, sys
from response import *
import s0
g_=('g',); gi=[bi[n] for n in B if n[0]=='g']; cb=1<<fi[('c',)]
trunc=lambda x:{k:v for k,v in x.items() if not any(k[0][i] for i in gi)}
gd=lambda k: sum(k[0][i] for i in gi)
cpart=lambda x:{k:v for k,v in x.items() if k[1]&cb}
def lincomb(vs,co):
    r={}
    for v,c in zip(vs,co):
        if c: r=add_(r,v,c)
    return r
def kernel_cols(vs):
    idx={}
    for v in vs:
        for k in v: idx.setdefault(k,len(idx))
    M=flint.nmod_mat(max(1,len(idx)),len(vs),P)
    for j,v in enumerate(vs):
        for k,c in v.items(): M[idx[k],j]=c
    N,r=M.nullspace()
    return [[int(N[j,c]) for j in range(len(vs))] for c in range(r)]
# 1. leading extended master action
S=s0.makeS0(1); assert not bracket(S,S) and not Delta(S); print("1. (S0,S0)=0 and Delta S0=0")
# 2. cohomology at weight six
A,ca=space(12,-1); Bv,cv=space(12,0); C,_=space(12,1)
dA=[delta(x) for x in A]; dB=[delta(x) for x in Bv]
for x in dA: assert not delta(x)
rA,rB=rank(dA),rank(dB); H0=len(Bv)-rB-rA
print("2. weight 6: dim C^-1,C^0,C^1 =",len(A),len(Bv),len(C)," ranks",rA,rB," H^0 =",H0); assert (len(A),len(Bv),rA,rB,H0)==(92,281,77,204,0)
rC=rank([delta(x) for x in C]); print("   H^1 =",len(C)-rC-rB); assert len(C)-rC-rB==0
# 3. gamma=0 (no supersymmetry) complex
def sp0(gh):
    r=[];cs=[]
    for c in contents(12,gh):
        if g_ not in dict(c):
            for x in invariants(c): r.append(x); cs.append(c)
    return r,cs
K,ck=sp0(-1); O,co=sp0(0)
dK=[trunc(delta(x)) for x in K]; dO=[trunc(delta(x)) for x in O]; img=[x for x in dK if x]; rk=rank(img)
h=len(O)-rank([x for x in dO if x])-rk; print("3. without supersymmetry ghosts H^0 =",h); assert h==8
# 4. integrated response vanishes on canonical maps (gauge part f*T)
free=lambda x: all(not any(B[i][0]=='*' for i,e_ in enumerate(k[0]) if e_) for k in x)
f2=[x for x in (trunc(y) for y in space(4,0)[0]) if x and not cpart(x) and free(x)]; assert len(f2)==2
U=kernel_cols([cpart(x) for x in dK]+[mul(f,t['cg']) for f in f2]); assert len(U)==41
for v in U:
    y=lincomb(dK,v[:len(K)]); assert not any(Z1(y,o) for o in (0,2,4,6))
print("4. 41 polynomial canonical maps: exact response zero at F^0,F^2,F^4,F^6")
# 5. Ward through gamma^n
res=[]
for n in range(4):
    vs=[x for x,c in zip(Bv,cv) if dict(c).get(g_,0)<=n]
    ker=kernel_cols([{k:v for k,v in delta(x).items() if gd(k)<=n} for x in vs])
    M=[x for x in (trunc(lincomb(vs,v)) for v in ker) if x]; res.append(rank(img+M)-rk)
print("5. classes surviving the Ward identity through gamma^0..3:",res); assert res==[8,3,0,0]
# 6. explicit non-supersymmetric classes do move the answer
j=[i for i,c in enumerate(co) if dict(c)=={('w',):3,('wb',):3}][0]
x=scal(O[j],inv(next(iter(O[j].values())))); r=Z1(x,4)*inv(Z0(4))%P
print("6. (wbar w)^3 alone: F^4 response / leading =",rat(r)," (units g->1, d=1)"); assert rat(r)=="-512/5"
assert rank(img+[x])==rk+1
print("all D502 checks passed")
