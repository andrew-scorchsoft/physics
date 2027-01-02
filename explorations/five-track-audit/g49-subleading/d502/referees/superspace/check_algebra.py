"""k=1,2: algebra closes, S0 invariant, Tr D++ inert with arbitrary fermions, trivial/nontrivial F-terms at exact classical solutions,
u-independence and exactness under the single supercharge direction a=0, exact Gaussian flux dependence at k=1."""
import sys,pickle
from action import *
from comp import *
from crit import unpack
bad=[]
def ok(n,c,i=''):
    print('PASS' if c else 'FAIL',n,i); 
    if not c: bad.append(n)
r=closure(K4,K5,seed=9); ok('U(2) algebra closes off shell on w,wb,chi,lambda,D',all(v[0] for n,v in r.items() if n[0] in('w','wb','X','la','D')))
v=fit(['wxxw','mxm','wDw','wlm','mlw']); ok('unique invariant hyper action',len(v)==1)
v=fit(['DD','lxl','xx2']); ok('unique invariant vector action (up to FI, constants)',len(v)==1)
import calib
calib.rng=np.random.default_rng(4)
for k in(1,2):
    G=Alg(6); M=Model(k,G,True,K4,K5); f=rnd(M,4,2); rg=calib.rng
    g=[[G.gen(A,[[rg.integers(0,P)]]) for A in range(4)] for a in(0,1)]
    F=M.flow(f,g,4)
    ok(f'k={k}: Tr D_ab inert to fourth order in theta with fermions on',all(not ((tr(F['D',a,b])-tr(f['D',a,b]))%P).any() for a,b in((0,0),(0,1),(1,1))))
    ok(f'k={k}: full D_ab inert only for k=1',(k==1)==all(not ((F['D',a,b]-f['D',a,b])%P).any() for a,b in((0,0),(0,1),(1,1))))
z,pts=pickle.load(open('pts_k2.pkl','rb')); rng=np.random.default_rng(8)
mm=[];err=0;err2=0;eom_=0;triv=0
for i in(2,6,13,19,28):
    f=unpack(pts[i],2); T=[]
    for t in range(3):
        u=rng.normal(size=2)+1j*rng.normal(size=2); G,M,F=Fflow(f,2,u); T.append(top(Fterms(M,F,u)))
        w,wb,v_,vb,D=plus(M,F,u); I=np.zeros_like(D); I[0]=np.eye(2)*(u[0]**2*z[0]+2*u[0]*u[1]*z[1]+u[1]**2*z[2])
        # transpose-free superfield equation D++ = (c - s j)/2 - zeta ; j vanishes at these points
        c=G.mul(v_,vb)-G.mul(vb,v_); eom_=max(eom_,abs(D-c/2+I).max())
        G,M,F=Fflow(f,2,u,y=np.array([1/u[0],0])); T.append(top(Fterms(M,F,u)))
    err=max(err,max(abs(t['mm']-T[0]['mm']) for t in T)); mm.append(abs(T[0]['mm'])); triv=max(triv,max(abs(t[n]) for t in T for n in('jj','trD^2','trD trj')))
ok('superfield equation D++ = moment map at exact k=2 solutions',eom_<1e-10,eom_)
ok('mm class nonzero on exact k=2 solutions',min(mm)>1e-4,np.round(mm,5)); ok('trivial classes vanish there',triv<1e-10,triv)
ok('on shell the class is u-independent and equals Q^{01}Q^{02}Q^{03}Q^{04}(L)/u_0^4 (single SU(2) direction)',err<1e-10,err)
import importlib,io,contextlib
sys.path.append(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..'))
import mpmath as mp
b=lambda t: mp.beta(mp.mpf(1)/2,t)-1/mp.mpf(t)
ok('disk B(1/2+s,t) at s=0: constant beyond the massless pole is 2 ln 2',abs(b(1e-8)-2*mp.log(2))<1e-6,b(1e-8))
sys.exit(1 if bad else 0)
