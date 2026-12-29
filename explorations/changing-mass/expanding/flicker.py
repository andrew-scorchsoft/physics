"""Check of the key step in the theorem. Flat 2D, mass m. Let the volume density flicker, a^2 = 1 +- A in fine cells of area v.
Claim: the mean square of the TRUE wave over the flickers equals the mean square of the step-by-step rule on a flat web of density 1/(A^2 v)."""
# The flicker here is far bigger than 1 (the theorem has A<1 and v->0), so two hits in one cell would not be negligible. They are left out:
# the flicker in a cell multiplies the wave arriving at that cell, not the wave it changes. That is the v->0 limit at fixed A^2 v.
import numpy as np,subprocess,sys,re
rng=np.random.default_rng(3)
def flick(m,T,rho,n,S):
    h=T/n; v=h*h/2; A=np.sqrt(1/(rho*v)); W0=m*m*h*h/4; g=np.ones((n+1,S))
    for i in range(n):
        q=np.ones((n+1,S)); w=np.full(n,W0); f=W0*A*rng.choice([-1.,1.],(n,S))
        for j in range(n): q[j+1]=(g[j+1]+q[j]-g[j]-w[j]*(g[j]+g[j+1]+q[j])/4)/(1+w[j]/4)-f[j]*(g[j+1]+q[j])/2
        g=q
    x=g[n]/2; return x.mean(),np.sqrt((x*x).mean()),np.sqrt((x**4).mean()-(x*x).mean()**2)/np.sqrt(S)/2/np.sqrt((x*x).mean())
for m,T,rho in ((3,4,20),(3,4,100),(3,8,20)):  # exact W (Theorem C2): 0.1928, 0.0639, 0.3248
    o=subprocess.run([sys.argv[1]]+[str(x) for x in(0,0,T,m,m,99,rho,20000,1)],capture_output=True,text=True).stdout
    s=re.search(r"step by step.*?rms\s+(\S+)",o).group(1)
    for n in (100,200,400): a,b,e=flick(m,T,rho,n,8000 if n==400 else 4000); print("m=%g tau=%g density %g: web rms %s   flicker rms %.4f +- %.4f (grid %d)"%(m,T,rho,s,b,e,n),flush=True)
