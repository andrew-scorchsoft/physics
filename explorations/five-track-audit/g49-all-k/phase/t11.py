from susy import *
C=3
# literal printed coefficients in components with Billo/DHKM-type raising s=t=1; colour reading "w_i row"
def go(lab,f1=1,f2=1,f3=1,fm=1,kap=1,s=1,t=1,e=etaS):
    r=solve(Model(2,t*C*f1,s*f2,s*f3,-2*I*fm,I,I*t,C,1,kap=kap,etaU=e),tr=False); print("%-58s kap=%2d cub=%d SUSY=%d"%(lab,kap,r['cubic_null'],r['susy']),flush=True)
a=-I
go("literal",kap=-1); go("adj chi vertices x(-i)",a,a,kap=-1); go("adj chi vertices x(-i)",a,a,kap=1); go("adj chi vertices x(+i)  [chi->-chi in adj only]",I,I,kap=-1); go("adj chi vertices x(+i)",I,I,kap=1)
go("only lam-lam-chi x(-i)",a,1,kap=-1); go("only th-th-chi x(-i)",1,a,kap=-1); go("x(-i) on lam, x(+i) on th",a,I,kap=-1)
go("equiv: th-th sign flip & mubarmu x(-i)",1,-1,1,a,kap=-1)
go("printed eta (A.6), adj x(-i)",a,a,kap=-1,e=etab)
