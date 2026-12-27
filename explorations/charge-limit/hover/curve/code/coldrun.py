# cold non-extremal holes at prescribed a: outputs area radius and charge
from cold import *
R0=float(sys.argv[1]); N=int(sys.argv[2]); shs=[float(x) for x in sys.argv[3].split(',')]
import glob; S={0:([f for pt in ('o_R%g_N20.pkl','f_R%g_N20.pkl','f_R%g_N16.pkl') for f in glob.glob(pt%R0)])[0]} if R0<.06 else {0:f'f_R{R0:g}_N16.pkl'}; Gx,qx,ax,zx=load(S[0]); 
psm=float(sys.argv[4]) if len(sys.argv)>4 else np.pi/2; s23=eval(sys.argv[5]) if len(sys.argv)>5 else (-.7,.7)
Gp=None; res=[]
for sh in shs:
    G=buildT(R0,sh,N,N,s2=s23[0],s3=s23[1],s4=Gx.par['s4'] if s23[1]==.7 else 4.9,psm=psm); G.fixa=True; G.R=R0
    if Gp is None:  # evaluate extremal solution at the new nodes (metric ratios only change near the cut)
        q={}
        for nm,e in G.els.items():
            q[nm]=evalpts(Gx,qx,e)
    else:
        q={}
        for nm,e in G.els.items(): q[nm]=evalpts(Gx,qx,e)
    a=ax; q,a,z,ok=newton(G,q,ax,zx,verbose=0,fixz=True,maxit=25); X=G.xi(q); Rh=Reff(G,q); Q=G.flux(q)/2
    TH=G.p*np.exp(G.p*sh)
    e=G.els[G.hole[0][0]]; 
    print(f'R0={R0} N={N} sh={sh} ok={ok} a={a:.7f} R_h={Rh:.7f} R_Q={np.sqrt((np.sqrt(1+12*Q*Q)-1)/6):.7f} T-scale={TH:.1e} xi={max(X.values()):.1e}',flush=True); res.append((sh,Rh,Q))
