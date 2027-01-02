from coh import *
from resp import *
import resp
res=pickle.load(open('res.pkl','rb'))
P1=2147483629
# (a) character check of invariant counts: sum over Weyl group of zero_mons at shifted weights
from basis import norm
from itertools import permutations
rho=[3,2,1,0]
def chardim(W2,gh):
    t=0; S_=sectors(W2,gh)
    for h,s1 in ((0,1),(2,-1)):
        for p in permutations(range(4)):
            wt=(h,)+tuple(rho[i]-rho[p[i]] for i in range(4))
            t+=s1*perm_sign(p)*sum(len(zero_mons(s,norm(wt))) for s in S_)
    return t
for W2 in (4,8,12):
    for gh in (-2,-1,0,1):
        n=chardim(W2,gh); assert n==len(res[W2][0][gh]),(W2,gh,n)
print('character check of all invariant dimensions OK')
# (b) F-degree: E1 page (d0 at fixed F degree) and filtration
FI_=GR.index('F')
for W2 in (8,12):
    C=res[W2][0]; D=res[W2][1]
    for f in range(0,4):
        B={q:[p for s,p in C[q] if s[FI_]==f] for q in (-2,-1,0,1)}
        r={q:rank([delta(p,'d0') for p in B[q]]) for q in (-2,-1,0)}
        if B[0]: print('weight',W2//2,'F-degree',f,'dims',[len(B[q]) for q in B],'rk d0',r,'ker',len(B[0])-r[0],'im',r[-1],'H0',len(B[0])-r[0]-r[-1],'H-1',len(B[-1])-r[-1]-r[-2])
    # filtration by F-degree of leading term for full differential: ker/im with lowest F-degree>=f
    nF=lambda m:sum(1 for i in m[0] if EV[i][0]=='F')
    ims=D[-1]; rk=rank(ims); line=[]
    for f in range(5):
        kf=sum(1 for s,p in C[0] if s[FI_]>=f)-rank([d for (s,p),d in zip(C[0],D[0]) if s[FI_]>=f])
        low=[{m:v for m,v in p.items() if nF(m)<f} for p in ims]
        line.append((kf,rk-rank(low)))
    print('  full: (dim ker, dim im) in F-filtration >=f:',line,'gr H0 by F-degree:',[line[i][0]-line[i][1]-line[i+1][0]+line[i+1][1] for i in range(4)])
# (c) closed weight-6 deformations with gauge vector along T: no c*(fermion bilinear)*w^* piece
C,D=res[12]; B=[p for s,p in C[0]]
bad=[i for i,(s,p) in enumerate(C[0]) if s[GR.index('c')]==1 and (s[GR.index('ws')]or s[GR.index('bs')]) and s[GR.index('l')]]
print('sectors of c*(lambda mu)*w^*:',[[(g,n) for g,n in zip(GR,C[0][i][0]) if n] for i in bad])
K=kernel(D[0]); rows=[{j:v[i] for j,v in enumerate(K) if i in v} for i in bad]
sub=nullspace([r for r in rows if r] ,len(K))
Kp=[comb(v,B) for v in K]; adm=[comb(v,Kp) for v in sub]
def zero(r): return all(x[0]==0 and x[1]==0 and not x[2] for x in r)
assert all(delta(p)=={} for p in adm)
print('closed',len(K),'admissible',len(adm),'nonzero responses',sum(not zero(response(p,4)) for p in adm),'with nonzero integrand',sum(bool(density(p)) for p in adm))
assert all(zero(response(p,4)) for p in adm)
# (d) weight-4 representatives
F2=ac.dot(ac.F,ac.F); reps=[V('g'),F2,P['FI'],S]
assert all(delta(p)=={} for p in reps)
assert rank(res[8][1][-1]+reps)==rank(res[8][1][-1])+4; print('weight-4 reps g, F.F, F.(M+L), S0 independent mod exact')
