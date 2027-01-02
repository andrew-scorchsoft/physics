"""Independent cross-check keeping the auxiliary triplet D and D* (off-shell formulation), ranks mod a 31-bit prime."""
import alg
from alg import *
reg('D00',0,4,0,0,2,Z4,'D'); reg('D01',0,4,0,0,0,Z4,'D'); reg('D11',0,4,0,0,-2,Z4,'D')
reg('Ds00',1,4,-1,0,-2,Z4,'Ds'); reg('Ds01',1,4,-1,0,0,Z4,'Ds'); reg('Ds11',1,4,-1,0,2,Z4,'Ds')
for s in ('00','01','11'): CONJ.append(('D'+s,'Ds'+s)); CP.append((VID['D'+s],VID['Ds'+s]))
import basis
basis.GR+=['D','Ds']
import coh, action as ac
from coh import *
DD={(0,0):V('D00'),(0,1):V('D01'),(1,0):V('D01'),(1,1):V('D11')}
ML={k:add(ac.M[k],ac.L[k]) for k in ac.M}
S=add(*[sc(CO[k],P[k]) for k in P if k not in('quad','FI')],sc(Fraction(-1,2),ac.dot(DD,DD)),sc(-1,ac.dot(DD,ac.F)),ac.dot(DD,ML))
assert Delta(S)=={} and brS(S,S)=={}
coh.GT=gens(S)
E=RA[0]; E[VID['D11']]=sc(2,V('D01'));E[VID['D01']]=V('D00');E[VID['Ds00']]=sc(-1,V('Ds01'));E[VID['Ds01']]=sc(-2,V('Ds11'))
for v in ALL+[VID['D'+s] for s in('00','01','11')]+[VID['Ds'+s] for s in('00','01','11')]:
    for EE in RA: EE.setdefault(v,{})
for EE in RA: assert deriv(S,EE,False)=={}
p0=2147483629
def nsp(rows,ncol):
    if not rows: return [{i:1} for i in range(ncol)]
    M=nmod_mat(len(rows),ncol,p0)
    for i,r in enumerate(rows):
        for j,v in r.items(): M[i,j]=int(v)%p0
    R,rk=M.rref(); piv=[];i=0
    for r in range(rk):
        while int(R[r,i])==0: i+=1
        piv.append(i); i+=1
    sp=set(piv); out=[]
    for f in range(ncol):
        if f in sp: continue
        d={f:1}
        for r,pc in enumerate(piv):
            v=int(R[r,f])
            if v: d[pc]=p0-v
        out.append(d)
    return out
coh.nullspace=nsp
def modc(images):
    nb=len(images)+40; M=nmod_mat(len(images),nb,p0); H={}
    for i,p in enumerate(images):
        r=defaultdict(int)
        for k,v in p.items():
            v=Fraction(v); v=v.numerator*pow(v.denominator,-1,p0)%p0
            if k not in H: H[k]=[(random.randrange(nb),random.randrange(1,p0)) for _ in range(3)]
            for u,c in H[k]: r[u]+=v*c
        for u,v in r.items(): M[i,u]=v%p0
    return M.rank()
def modred(p): 
    return {k:x for k,x in ((k,Fraction(v).numerator*pow(Fraction(v).denominator,-1,p0)%p0) for k,v in p.items()) if x}
for W2,exp in ((4,0),(8,4),(12,0)):
    B={q:[p for s,p in invariants(W2,q)] for q in (-2,-1,0)}
    D={q:[modred(delta(p)) for p in B[q]] for q in B}
    for p in D[-1][:20]: assert modred(delta(p))=={}
    r={q:modc(D[q]) for q in B}

    assert modc(B[0]+D[-1])==len(B[0])
    h=len(B[0])-r[0]-r[-1]; print('off-shell weight',W2/2,'dims',[len(B[q]) for q in B],'ranks',r,'H0',h,flush=True); assert h==exp
