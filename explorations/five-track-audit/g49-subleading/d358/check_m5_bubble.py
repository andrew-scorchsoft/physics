"""Independent compact-KK DBI bubble Fourier and absolute calibration checks.
The truncation is not a full M-theory calculation.
"""
import mpmath as mp
import sympy as sp
mp.mp.dps=40

def finite_bubble_kernel(q,y,A):
    total=mp.mpf(0)
    for n in range(1,q+1):
        if q % n: continue
        r=q//n
        a=A*n*n*y*y; b=mp.pi**2*r*r/A
        # Double signed (n,r), nr=q; t=t0 exp(w), removes sharp proper-time saddle.
        t0=mp.sqrt(b/a)
        f=lambda w: mp.sqrt(mp.pi/A)*(t0*mp.exp(w))**(-mp.mpf('0.5'))*mp.exp(-a*t0*mp.exp(w)-b/(t0*mp.exp(w)))
        # For y>=.7, |w|>8 entirely negligible even at q=1.
        total+=2*mp.quad(f,[-8,-2,0,2,8])
    return total

def target(q,y):
    return 2*sum(mp.mpf(1)/r for r in range(1,q+1) if q%r==0)*mp.exp(-2*mp.pi*q*y)

# Independent exact product Fourier sampling of -4 log|eta|; abs evaluation via |1-z|.
for y in [mp.mpf('.7'),mp.mpf('1.1')]:
    N=128
    z=[mp.exp(2j*mp.pi*j/N-2*mp.pi*y) for j in range(N)]
    vals=[-4*sum(mp.log(abs(1-w**n)) for n in range(1,25)) for w in z]
    for q in [1,2,3,4,6]:
        fourier=sum(f*mp.cos(2*mp.pi*j*q/N) for j,f in enumerate(vals))/N
        truth=target(q,y)
        assert abs(fourier-truth)<mp.mpf('1e-38') or abs(fourier/truth-1)<mp.mpf('1e-28')
        for A in [mp.mpf('.03'),mp.mpf('1.4'),mp.mpf('31')]:
            numerical=finite_bubble_kernel(q,y,A)
            assert abs(numerical/truth-1)<mp.mpf('1e-29'),(q,y,A,numerical,truth)
print('Two independent evaluations: KK proper-time Fourier and eta product agree for k=1,2,3,4,6 at two shapes and three torus scales')

Pi=sp.pi; Mp,T,G,K=sp.symbols('M_pl T3 G K',positive=True)
# All-incoming stripped canonical tree amplitude, zero instanton.
Tcanon=Mp**4/(2*Pi)**3
lam=1/(2*Tcanon)
assert sp.simplify(lam*G.subs(G,4*K)-16*Pi**3*Mp**-4*K)==0
# A factor 1/2 for the two-state ordered cut: sum over *all* q and ±q.
coeff=lam**2*4/(2*8*Pi**2)
assert sp.simplify(coeff-4*Pi**4/Mp**8)==0
print('Bubble coefficient in SWY units, k=1, K(s²+t²+u²)e^{2πiτ}:',coeff)
# Loop dimension diagnostic, not a physical contribution.
for L in range(1,5):
    print('leading-worldvolume L=',L,'mass dimension of 8-derivative local coefficient numerator:',4*L-4,'relative loop scale exponent:',3*(L-1))
