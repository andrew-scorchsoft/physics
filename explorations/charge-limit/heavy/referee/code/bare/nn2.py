import hv; from hv import *
import sys
p3=1.5; hv.muz=lambda zh: (lambda r: zh*(1+(zh*r)**2)**-p3)
N=int(sys.argv[1]); C=dict(s2=-.35,s3=.35,psm=.4,cbl=[.35,1.4,2.4,3.6,5.,7.]); start=sys.argv[2]; tag=sys.argv[3]
G,q,a,zh=load(start); hist=[]; first=True
for R in map(float,sys.argv[4:]):
    while True:
        P=auto(R,N); P.update(C); G1=build(**P)
        q0={nm:evalpts(G,q,e) for nm,e in G1.els.items()} if first else transfer(G,q,G1)
        if len(hist)>1: (r1,a1,z1),(r2,a2,z2)=hist[-2:]; f=(R-r2)/(r2-r1); ag,zg=a2+f*(a2-a1),z2+f*(z2-z1)
        else: ag,zg=a,zh
        t=time.time(); q1,a1,z1,ok=newton(G1,q0,ag,zg,verbose=0,maxit=18,cap=.5)
        if ok: break
        print('retry',R,flush=True); 
        if abs(R-G.R)<.03: sys.exit('fail')
        R=(R+G.R)/2
    X=G1.xi(q1); print(tag,R,ok,'%.6f %.6f'%(a1,z1),'xi %.1e'%max(X.values()),max(X,key=X.get),'t%.0f'%(time.time()-t),flush=True)
    G,q,a,zh=G1,q1,a1,z1; first=False; hist.append((R,a,zh)); save(G,q,a,zh,f'{tag}_R{R:g}.pkl')
