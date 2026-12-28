"""Drive sprinkle.c: R in bins of look-back conformal time = (c/rho) N_links / int G a^4 dV, c = sqrt(rho/6)/2pi."""
import subprocess,sys,numpy as np
sys.path.insert(0,__file__.rsplit('/',1)[0]); import ratio as Q
exe=sys.argv[1]; nb=8
def run(model,T,a,rho,nrep,tab="",seed0=1):
    x,w=np.polynomial.legendre.leggauss(200);x=(x+1)/2;w=w/2
    m4=min(6*np.sum(w*x*(1-x)*a(x*t)**4) for t in np.linspace(T/20,T,20))
    S2=np.sqrt(24*11/(np.pi*rho*m4)); H=[]
    for s in range(nrep):
        r=subprocess.run([exe,str(s+seed0),repr(float(rho)),repr(float(S2)),str(model),repr(float(T)),str(nb)],input=tab,capture_output=True,text=True)
        H.append([int(k) for k in r.stdout.split()])
    H=np.array(H,float); info=r.stderr.strip()
    Rth=lambda t:a(t)*a(0)/np.sqrt(6*np.sum(w*x*(1-x)*a(x*t)**4))
    e=np.linspace(0,T,nb+1); out=[]
    for i in range(nb):
        t=e[i]+(e[i+1]-e[i])*x; W=w*(e[i+1]-e[i]); true=np.sum(W*a(t)**3*t)/a(0)
        th=np.sum(W*a(t)**3*t*np.array([Rth(k) for k in t]))/a(0)/true
        c=np.sqrt(rho/6)/(2*np.pi)/rho; est=c*H[:,i]/true
        out.append((1/a((e[i]+e[i+1])/2)-1,th,est.mean(),est.std(ddof=1)/np.sqrt(nrep)))
    # bins of one run are correlated (shared blockers), so also test the per-run total, weighted by the true signal
    Tr=[(lambda t,W:np.sum(W*a(t)**3*t)/a(0))(e[i]+(e[i+1]-e[i])*x,w*(e[i+1]-e[i])) for i in range(nb)]
    tot=np.sqrt(rho/6)/(2*np.pi)/rho*H.sum(1)/sum(Tr); th=sum(o[1]*k for o,k in zip(out,Tr))/sum(Tr); se=tot.std(ddof=1)/np.sqrt(nrep)
    print("  whole cone: theory %.4f sprinkled %.4f +- %.4f pull %.1f (%d runs)"%(th,tot.mean(),se,(tot.mean()-th)/se,nrep))
    print(info,"S2",S2)
    for o in out: print("  zmid %.3f  theory %.4f  sprinkled %.4f +- %.4f  pull %.1f"%(*o,(o[2]-o[1])/o[3]))
    sys.stdout.flush()
D,a=Q.a_of_eta(2.,Q.Or); tab="\n".join("%.15g %.15g"%(t,a(t)) for t in np.linspace(0,D,4001))
print("LCDM z=2, rho 2e8"); run(2,D,a,2e8,400,tab,5001)
print("Minkowski"); run(0,1.,lambda t:1+0*t,1e8,12)
print("de Sitter"); run(1,1.,lambda t:1/(1+t),3e8,12)
print("LCDM to z=2, T=",D); run(2,D,a,2e9,20,tab)
