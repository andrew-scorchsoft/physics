# continuation in the profile power n at fixed R, then in R (referee; uses hv solver with another boundary profile)
import hv; from hv import *
PW=[4.]
hv.muz=lambda zh: (lambda r: zh*(1+(zh*r)**2)**-PW[0])
import pickle
if __name__=='__main__':
    G,q,a,zh=load('c_R0.7067_N16.pkl')
    for p in (3.5,3.,2.5,2.2,2.,1.8,1.65,1.5):
        PW[0]=p; q1,a1,z1,ok=newton(G,q,a,zh,verbose=0,maxit=25,cap=.5); print('n',2*p,ok,a1,z1,flush=True)
        if not ok: sys.exit()
        q,a,zh=q1,a1,z1
    save(G,q,a,zh,'n3_R0.7067.pkl'); hist=[(G.R,a,zh)]
    for R in (.78,.8621,1.,1.18,1.3072,1.4344,1.6):
        G1=build(R,16,16)
        if len(hist)>1: (r1,a1,z1),(r2,a2,z2)=hist[-2:]; f=(R-r2)/(r2-r1); ag,zg=a2+f*(a2-a1),z2+f*(z2-z1)
        else: ag,zg=a,zh
        q1,a1,z1,ok=newton(G1,transfer(G,q,G1),ag,zg,verbose=0,maxit=20,cap=.5); X=G1.xi(q1); print('n3',R,ok,'%.6f %.6f'%(a1,z1),'xi %.1e'%max(X.values()),flush=True)
        if not ok: sys.exit()
        G,q,a,zh=G1,q1,a1,z1; hist.append((R,a,zh)); save(G,q,a,zh,f'n3_R{R:g}.pkl')
