# Independent checks of the pieces: known formulas against the program and brute force on small orders.
import numpy as np, subprocess, itertools, math
from scipy.special import jv, i0, eval_laguerre
from scipy.integrate import quad
R='/tmp/claude-0/s/766337036446/scratchpad/referee2/ref2'
def run(*a):
    o=subprocess.run([R]+[str(x) for x in a],capture_output=True,text=True); 
    return o.stderr, np.array([[float(y) for y in l.split()] for l in o.stdout.splitlines() if l[0]!='#'])
print("1. uniform mass, tau 12, rho 1, 6000 webs")
e,d=run('F',12,1,6000,7,1,1); m=1;t=12.;rho=1.
print("   errors from order->rank step:",e.count('not'), " largest rank displacement",d[:,6].max())
print("   M vs L_N/2: max diff",abs(d[:,3]-.5*eval_laguerre(d[:,0],.5)).max())
U2=lambda k:.25*sum(k**j/math.factorial(j)*jv(j,m*t)**2 for j in range(40))
print("   E K^2, density-rho rule: theory %.5f sim %.5f+-%.5f"%(U2(.5),(d[:,3]**2).mean(),(d[:,3]**2).std()/6000**.5))
print("   E X^2 (=U), kappa=m^2/rho: theory %.5f sim %.5f+-%.5f"%(U2(1.),(d[:,2]**2).mean(),(d[:,2]**2).std()/6000**.5))
# chain sum mean square from the Volterra series in V: coefficients of J0^2/4 and convolution on uv
import mpmath as mp
def Mexact(t,D2,rho,m2=1.):   # Laplace: M = 1/(4 sqrt(s^2+2 m2 s) - D2/rho), V^k/k!^2 <-> s^-(k+1)
    mp.mp.dps=60; K=220; x=mp.mpf(1)
    F=[mp.mpf(-m2/2)**k*mp.binomial(2*k,k)/4 for k in range(K)]
    M=[mp.mpf(0)]*K
    for k in range(K): M[k]=F[k]+mp.mpf(D2)/rho*sum(F[i]*M[k-1-i] for i in range(k))
    V=mp.mpf(t)**2/2
    return float(sum(M[k]*V**k/mp.factorial(k)**2 for k in range(K)))
print("   E C^2 theory %.4f sim %.4f+-%.4f"%(Mexact(12,1,1),(d[:,1]**2).mean(),(d[:,1]**2).std()/6000**.5))
print("   closed form in Theorem 6: tau 12 %.4f (exact %.4f); tau 30 %.4f (exact %.4f)"%tuple(sum([[ .5*i0(t*(2*((1+1/16)**.5-1))**.5)/(4*(4+.25)**.5), Mexact(t,1,1)] for t in (12,30)],[])))
print("2. exactness of rule X and of M's average, tau 6 (many webs)")
for c in 'ABCDEG':
    e,d=run(c,6,1,20000,11,1,1); o=subprocess.run([R,c,'6','1','0','1','0','0'],capture_output=True,text=True).stdout.split()
    G=float(o[8]); print("  ",c,"true %.5f"%G,"  ".join("%s %.5f+-%.5f"%(n,d[:,k].mean(),d[:,k].std()/len(d)**.5) for n,k in (('chain',1),('X',2),('M',3),('Mraw',4))),"fails",e.count('not'))
print("3. realisers of small orders: brute force against 'flip + swap twins' rule")
for n in (5,6,7):
    byorder={}
    for p in itertools.permutations(range(n)):
        # labelled order on points labelled by u-rank is not canonical: count realisers directly
        pass
    import collections
    good=tot=0
    for p in itertools.permutations(range(n)):
        ok=all(max(p[i:i+k])-min(p[i:i+k])!=k-1 for k in range(3,n) for i in range(n-k+1))
        if not ok: continue
        tot+=1
        if n==7 and tot%40: continue
        lt=np.array([[i<j and p[i]<p[j] for j in range(n)] for i in range(n)])
        # all realisers: transitive orientations of the incomparability graph = pairs of linear extensions
        ext=[q for q in itertools.permutations(range(n)) if all(not lt[i][j] or q[i]<q[j] for i in range(n) for j in range(n))]
        S=0; mx=0
        inc=[(i,j) for i in range(n) for j in range(i+1,n) if not lt[i][j]]
        E=set(ext)
        for q in ext:
            # second extension is forced: P plus the reversed incomparable pairs
            r=[sum(1 for i in range(n) if lt[i][j] or (i!=j and not lt[j][i] and q[i]>q[j])) for j in range(n)]
            if sorted(r)==list(range(n)) and tuple(r) in E:
                S+=1; id_=list(range(n)); d1=max(max(abs(q[i]-i) for i in id_),max(abs(r[i]-p[i]) for i in id_)); d2=max(max(abs(r[i]-i) for i in id_),max(abs(q[i]-p[i]) for i in id_)); mx=max(mx,min(d1,d2))
        tw=sum(1 for i in range(n-1) if p[i]-p[i+1]==1)
        good+= (S==2*2**tw and mx<=1)
        if not (S==2*2**tw and mx<=1): print("   FAIL",p,S,tw,mx)
    print("   n=%d: orders with no interval of size 3..n-1: %d of %d; claim holds on all tested: %d"%(n,tot,math.factorial(n),good))
