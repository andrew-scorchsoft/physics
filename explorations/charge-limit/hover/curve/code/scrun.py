from scalar import *
# (Delta,q) tests over R: near-horizon threshold q_BF and the full lowest zero-mode charge q_min for throat lengths L
import scalar
for R in map(float,sys.argv[1:]):
    G0,q0,a0,z0=load(f'f_R{R:g}_N16.pkl'); p=np.sqrt(1+6*R*R)
    for D in (8,2):
        m2=D*(D-3.); out=[]
        for Lp in (12,24):
            RL[0]=min(3.2,5/p); G=throatgrid(G0,max(2.5,-np.log(min(R,1))+1.5)+Lp/p,14); 
            if D==8 and True: q={nm:evalpts(G0,q0,e) for nm,e in G.els.items()}
            lam,x=lowest(G,q,m2); out.append(np.sqrt(lam) if lam>0 else -1)
        x=R*R; rad=(m2*x/(1+6*x)+.25); qb=np.sqrt(rad*(1+6*x)**2/(x*(1+3*x))) if rad>0 else np.nan
        # where does the mode sit: throat or outside
        print(f'R={R:g} a={a0:.5f} Delta={D} q_BF={qb:.4f} q_min(L)='+' '.join('%.4f'%o for o in out),flush=True)
