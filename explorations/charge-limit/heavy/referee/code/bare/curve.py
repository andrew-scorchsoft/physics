# continuation in R at resolution N:  curve.py N start.pkl R1 R2 ...
from hv import *
N=int(sys.argv[1]); G0,q0,a0,z0=load(sys.argv[2]); hist=[(G0.R,a0,z0)]
fo=open(f'curve_N{N}.txt','a')
targets=[float(x) for x in sys.argv[3:]]
for T in targets:
    while G0.R!=T:
        R=T; tries=0
        while True:
            G=build(R,N,N); 
            if len(hist)>1:
                (R1,a1,z1),(R2,a2,z2)=hist[-2:]; f=(R-R2)/(R2-R1); ag,zg=a2+f*(a2-a1),z2+f*(z2-z1)
            else: ag,zg=a0,z0
            q,a,zh,ok=newton(G,transfer(G0,q0,G),ag,zg,verbose=0,maxit=14,cap=.5)
            if ok: break
            tries+=1; R=G0.R+(R-G0.R)/2; print('  retry',R,flush=True)
            if tries>6: sys.exit('fail')
        X=G.xi(q); m=max(X,key=X.get); L=f'{R:.6g} {a:.9f} {zh:.7f} {X[m]:.1e} {m} hole:{max(X["T1"],X["N1"],X["N2"]):.1e} flux:{G.flux(q)/2/(R*np.sqrt(1+3*R*R))-1:.1e}'
        print(L,flush=True); fo.write(L+'\n'); fo.flush(); save(G,q,a,zh,f'c_R{R:.6g}_N{N}.pkl')
        G0,q0,a0,z0=G,q,a,zh; hist.append((R,a,zh))
