from eng import *
import time,pickle
t=time.time(); out={}
def has(s,g): return s[GR.index(g)]>0
GR=basis.GR
for W2 in (4,8,12):
    B={q:invariants(W2,q) for q in (-2,-1,0)}
    print('weight',W2/2,'inv dims',[len(B[q]) for q in B],round(time.time()-t),flush=True)
    D={q:[d(p) for s,p in B[q]] for q in B}
    for p in D[-1][::max(1,len(D[-1])//40)]: assert d(p)=={}
    print('d done',round(time.time()-t),flush=True)
    for lab,ok in (('with c3',lambda s:True),('no c3',lambda s:not has(s,'C')),('no phi psi c3',lambda s:not(has(s,'C') or has(s,'p') or has(s,'q')))):
        # NB dropping C is a subcomplex (sC never produced); dropping phi,psi too is a subcomplex
        I={q:[i for i,(s,p) in enumerate(B[q]) if ok(s)] for q in B}
        r={q:rk([D[q][i] for i in I[q]]) for q in B}
        print(' ',lab,'dims',[len(I[q]) for q in B],'ranks',r,'H0',len(I[0])-r[0]-r[-1],'H-1',len(I[-1])-r[-1]-r[-2],round(time.time()-t),flush=True)
        if W2==12: assert len(I[0])-r[0]-r[-1]=={'with c3':2,'no c3':1,'no phi psi c3':0}[lab]
    out[W2]=(B,D)
pickle.dump((out,list(EV),list(OD)),open('A.pkl','wb'))
