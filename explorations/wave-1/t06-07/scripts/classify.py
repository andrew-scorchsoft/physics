"""Which photon-graviton corrections are visible to small tides on extremal holes of every charge mix?
A nonzero determinant mod p proves the matching rational determinant is nonzero, so the ranks below are certified lower bounds."""
import sys, random
from tides import *
WEIGHT={4:{0:['FF_FbFb'],2:['WFF'],4:['FF_FF']},
        6:{0:['WWW','WFF_FbFb','dFF_dFbFb'],2:['WW_FF','FWWF','WW_FbFb','FF2_FbFb','FbFdFdF'],4:['WFF_FF','dFF2'],6:['FF3']}}
SELFCONJ=('FF_FbFb','dFF_dFbFb')
PAIRS=(('Ur','Us'),('Vr','Vs'),('Ur','Vs'))
def table(p,ls,first='e'):
    """rows[(l,first parity,second parity,pair)] = residues; mixed-parity ones divided by i. first='e': static aligned tides only."""
    c=Calc(p,4); ops=[o for d in WEIGHT.values() for v in d.values() for o in v]; T={}
    for l in ls:
        for a in first:
            for b in 'eo':
                for A,B in PAIRS:
                    r=c.resf(l,(a,A),(b,B),ops,(2,)); s=1 if a==b else pow(c.im,-1,p); T[l,a,b,A,B]={k:r[k]*s%p for k in ops}
    return T
def matrix(T,ops,same,mixed,extra=None):
    """WW_FbFb has weight -2; it's paired with weight 2 through its complex conjugate, which flips mixed-parity residues."""
    return [[v[o]*(-1 if o=='WW_FbFb' and k[1]!=k[2] else 1) for o in ops] for k,v in T.items() if (same if k[1]==k[2] else mixed)]
def kernel(Ms,ps):
    out=[]; n=len(Ms[0][0]); K=[]
    for M,p in zip(Ms,ps):
        R,pv=rref([[x%p for x in r] for r in M],p,range(n)); fr=[c for c in range(n) if c not in pv]
        K.append([[1 if c==f else (-R[pv[c]][f]%p if c in pv else 0) for c in range(n)] for f in fr])
    return [[str(recon([k[i][j] for k in K],ps)) for j in range(n)] for i in range(len(K[0]))]
def report(ls=(2,3),primes=PRIMES[:3],first='e'):
    Ts=[table(p,ls,first) for p in primes]; res={}
    for order,W in WEIGHT.items():
        for w,ops in W.items():
            jobs=[('',ops,True,True)] if w else [(' real part',ops,True,False),(' imaginary part',[o for o in ops if o not in SELFCONJ],False,True)]
            for tag,o,s,m in jobs:
                if not o: continue
                Ms=[matrix(T,o,s,m) for T in Ts]; r=min(rank(M,p) for M,p in zip(Ms,primes)); k=kernel(Ms,primes); res[order,w,tag]=(r,len(o),[dict((a,b) for a,b in zip(o,v) if b!='0') for v in k])
                print(f'{order}-derivative, charge weight {w}{tag}: {r} of {len(o)} visible; invisible: {res[order,w,tag][2]}')
    return res,Ts
if __name__=='__main__':
    print('--- l=2 only'); report((2,),PRIMES[:1]); print('--- l=2,3'); res,Ts=report()
    # planted failure: a duplicated operator must cost one rank
    M=[r+[r[0]] for r in matrix(Ts[0],WEIGHT[6][4],True,True)]; print('planted duplicate detected:',rank(M,PRIMES[0])==2)
