"""The 2D de Sitter kernel k(n): exact differences, its growth, and where its Poisson average stops converging."""
import mpmath as mp
mp.mp.dps=150
def run(eps,m2H2,N=170):
    # n!-free form: g(v)=1/2 F(-nu,nu+1;1;1-e^{eps v}); k(n)/n! are the Taylor coefficients of e^v g(v)
    e=mp.mpf(eps); c=[mp.mpf(1)]
    for i in range(N): c.append(c[-1]*(i*(i+1)+mp.mpf(m2H2))/(i+1)**2)
    # difference form from expanding/REPORT.md: k(n)=1/2 sum_k (-1)^k c_k Delta^k, Delta^k=sum_j (-1)^(k-j) C(k,j)(1+j eps)^n
    k=[]
    for n in range(N+1):
        k.append(mp.mpf(1)/2*sum((-1)**q*c[q]*sum((-1)**(q-j)*mp.binomial(q,j)*(1+j*e)**n for j in range(q+1)) for q in range(n+1)))
    print(f"eps={eps} m2/H2={m2H2}: |k(n)| at n=5,20,40,80,{N}:",[mp.nstr(abs(k[n]),4) for n in (5,20,40,80,N)])
    r=[(max(abs(k[n]/mp.factorial(n)) for n in range(q-12,q+1)))**(mp.mpf(1)/q) for q in (60,100,N)]
    print("   coefficient root |k/n!|^(1/n):",[mp.nstr(x,5) for x in r]," claimed limit eps/2pi =",mp.nstr(e/(2*mp.pi),5))
    nu=(-1+mp.sqrt(1-4*mp.mpf(m2H2)))/2
    for f in (.3,.6,1.2):
        v=f*2*mp.pi/e; tr=mp.re(mp.hyp2f1(-nu,nu+1,1,1-mp.exp(e*v)))/2; t=[mp.exp(-v)*v**n*k[n]/mp.factorial(n) for n in range(N+1)]
        print(f"   v={f} of 2pi/eps: true {mp.nstr(tr,6)}, sums to n={N//2},{N}:",mp.nstr(sum(t[:N//2]),6),mp.nstr(sum(t),6)," square sums:",[mp.nstr(sum(mp.exp(-v)*v**n*k[n]**2/mp.factorial(n) for n in range(q)),4) for q in (N//4,N//2,N)])
for a in ((1.,5.),(.5,20.),(2.,1.)): run(*a,N=110)
