# path.py N tag start.pkl n:R n:R ...   refined-corner grid; continuation in (n,R); prints a and x_c
import sys; ARG=sys.argv[1:]; sys.argv=['x']
import hv; from hv import *
PW=[4.]; f=lambda zh:(lambda r: zh*(1+(zh*r)**2)**-PW[0]); hv.muz=f
from thc import *
hv.muz=f; hv.Grid.step.__globals__['muz']=f
N=int(ARG[0]); tag=ARG[1]; G,q,a,zh=load(ARG[2]); C=dict(s2=-.35,s3=.35,psm=.4,cbl=[.35,1.4,2.4,3.6,5.,7.]); n0=float(ARG[3])
def solve(n,R,G,q,a,zh):
    PW[0]=n/2; P=auto(R,N); P.update(C); G1=build(**P)
    same=G.par.get('N')==N and G.par['cbl']==C['cbl'] and G.par['ka']==G1.par['ka']
    q0=transfer(G,q,G1) if same else {nm:evalpts(G,q,e) for nm,e in G1.els.items()}
    return (G1,)+newton(G1,q0,a*np.sqrt((84*R*R+60)/(84*G.R**2+60)),zh,verbose=0,maxit=16,cap=.5)
cn,cR=n0,G.R; t=time.time(); force=G.par['N']!=N
for it in ARG[4:]:
    n,R=map(float,it.split(':'))
    while force or (cn,cR)!=(n,R):
        force=False
        fr=1.; 
        while True:
            t=time.time(); nn,RR=(n,R) if fr==1 else (cn+fr*(n-cn),cR+fr*(R-cR))
            G1,q1,a1,z1,ok=solve(nn,RR,G,q,a,zh)
            if ok: break
            fr/=2; print('  half step',fr,flush=True)
            if fr<.05: sys.exit('fail')
        G,q,a,zh,cn,cR=G1,q1,a1,z1,nn,RR; save(G,q,a,zh,f'p_{tag}_n{nn:g}_R{RR:g}_N{N}.pkl')
    X=G.xi(q); m=max(X,key=X.get); x,fb,xb=xc(G,q,8.)
    print(f'N={N} n={cn:g} R={cR:g} a={a:.6f} zh={zh:.5f} xi={X[m]:.1e}@{m} x_BF={xb:.6f} lamBF={fb:+.4f} x_c={x} t={time.time()-t:.0f}',flush=True)
