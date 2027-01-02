from coh import *
import time
t=time.time()
P1,P2=2147483629,2147483587
res={}
for W2 in (4,8,12):
    C={q:invariants(W2,q) for q in (-2,-1,0,1)}
    B={q:[p for s,p in C[q]] for q in C}
    print('weight',W2/2,'dims gh -2..1',[len(B[q]) for q in B],round(time.time()-t))
    for which in (('cl','all') if W2>=4 else ()):
        D={q:[delta(p,which) for p in B[q]] for q in (-2,-1,0)}
        # nilpotency
        for q in (-2,-1,0):
            for p in D[q]: assert delta(p,which)=={}
        r={q:rank(D[q]) for q in D}
        assert all(rankp(D[q],p)==r[q] for q in D for p in (P1,P2)) 
        print('  ',which,'ranks',r,'ker0',len(B[0])-r[0],'H0',len(B[0])-r[0]-r[-1],'H-1',len(B[-1])-r[-1]-r[-2],round(time.time()-t),flush=True)
    res[W2]=(C,D)
pickle.dump(res,open('res.pkl','wb'))
