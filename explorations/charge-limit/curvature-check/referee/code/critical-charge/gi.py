# gauge-independent check of stored solutions: plain Einstein+Maxwell+scalar residual (no DeTurck term), own tensors
import sys;sys.path.insert(0,'../code')
from ev import *
for n in sys.argv[1:]:
    z=np.load(f'state/{n}.npz',allow_pickle=True);sp=list(z['spec']);q=float(z['q']);a=float(z['a']);g=grid(sp);u=np.asarray(z['u'],float)
    U=u.reshape(7,g.nx,g.ny)
    # boundary data at x=1
    bA=abs(U[5][-1]-a*(1-g.y**2)**8).max();bg=max(abs(U[i][-1]-(0 if i==2 else 1)).max() for i in range(5))
    rng=np.random.default_rng(1);X=np.r_[rng.uniform(.01,.97,3000),rng.uniform(.003,.08,3000)];Y=np.r_[rng.uniform(.03,.97,3000),rng.uniform(sp[3][0]-.08,sp[3][0]+.05,3000)]
    r=eqs(X,Y,at(g,u,X,Y),q,full=True);E=r['Ric']+3*r['g']-r['S'];M=E4('ac...,cb...->ab...',r['gi'],E)
    m=np.sqrt(abs(E4('ab...,ba...->...',M,M)));Rm=np.sqrt(abs(E4('ab...,bc...,cd...,da...->...',r['gi'],r['Ric'],r['gi'],r['Ric'])))
    e,y,s=evalu(u,q,sp,full=True)
    print(f'{n} a {a} q/qW {q/2:.5f} O2 {e["O2"]:.5f} maxK {e["Ktx"]:.1f}; bdry A {bA:.1e} metric {bg:.1e}; Einstein resid |E|/|Ric| max {(m/Rm).max():.1e} median {np.median(m/Rm):.1e}; Maxwell {abs(r["E"][5]).max():.1e} scalar {abs(r["E"][6]).max():.1e}',flush=True)
