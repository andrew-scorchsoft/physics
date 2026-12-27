"""Can the best p<=eps/3 fit be joined to perturbative QCD? Integral test of Komoltsev and Kurkela (2111.05350): from (mu,n,p) at the centre of the
heaviest star, some causal matter must reach mu=2.6 GeV, n=6.47/fm^3, p=3823 MeV/fm^3. Also a second solver on the best fit's stars.
Energy unit 1e15 g/cm^3 = 560.96 MeV/fm^3."""
import numpy as np
from joint import *
from independent import star2
U=560.959; muH,nH,pH=2600.,6.47,3823.
def report(set_,s,x):
    F=Fit('SLy',1.,s,SETS[set_],x=x); c,v=best(F); P,E,K=F.mat(v); n=.16; e,p=E[len(F.k)],P[len(F.k)]
    n*=1.; e0=(F.e[-1]+F.p[-1])*U/n   # chemical potential at the trusted density
    mu=e0; T=[]
    g=np.geomspace(F.pm*1.001,2e3*F.pm,200); ok=[(q,star(P,E,K,q,1e-8)) for q in g]; ok=[(q,r) for q,r in ok if r and r['ok']]; pc=max(ok,key=lambda t:t[1]['M'])[0]
    q0=F.p[-1]
    for i in range(len(F.k),len(P)):
        b=min(P[i+1] if i+1<len(P) else np.inf,pc)
        if b<=P[i]: break
        en=E[i]+K[i]*(b-P[i]); mu*=((en+b)/(E[i]+P[i]))**(1/(1+K[i])); ec=en; q0=b
    nc=(ec+q0)*U/mu; pp=q0*U; dp=pH-pp; lo=(muH**2-mu**2)/(2*mu)*nc; hi=(muH**2-mu**2)/(2*muH)*nH
    k=[(q,r) for q,r in ok if abs(r['M']*MU-1.4)<.05][0]; r2=star2(np.array(P),np.array(E),np.array(K),k[0]); r2b=k[1]
    print(set_,'s',round(s,3),'x',x and round(x,3),'chi2 %.2f'%c,'centre of heaviest star: mu %.0f MeV n/n0 %.1f p %.0f MeV/fm3 p/eps %.3f'%(mu,nc/.16,pp,q0/ec),'| needs %.0f <= %.0f <= %.0f, n<=%.2f/fm3: %s'%(lo,dp,hi,nH*mu/muH,lo<=dp<=hi and nc<=nH*mu/muH),
      '| second solver at 1.4: R %.3f vs %.3f, Lambda %.1f vs %.1f'%(r2['R']*KMU,r2b['R']*KMU,r2['L'],r2b['L']),flush=True)
    j=len(F.k); print('   layers beyond n0 (p MeV/fm3, eps, dp/deps):',[(round(P[i]*U,1),round(E[i]*U,0),round(1/K[i],3)) for i in range(j,len(P))])
report('xpsi',1.,1/3); report('brandes',1.,1/3); report('xpsi',1/3,None)
