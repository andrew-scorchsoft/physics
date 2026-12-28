# Method B: covariant phase space.  W = int_{t=0} omega^0(h, L_zeta h), Wald-Zoupas/Hollands-Wald current of GR in flat space,
# zeta = ((1-r^2-t^2)/2) d_t - t x.d (conformal Killing, kappa=1, R=1).   Claim (derived in blind.md), TT gauge, edge at r=1,t=0:
#   4 (A2 - 2 V2) = -(E_can) + int h_ij h_ij d^3x - (1/2) oint h_rr^2,    E_can = 16 pi G W (normalised below)
# A2-2V2 computed independently from the explicit second-order metric (blind-explicit.py AV2).
import sys, importlib; sys.dont_write_bytecode=True
globals().update({k:v for k,v in vars(importlib.import_module('blind-explicit')).items() if not k.startswith('__')})
rng=np.random.default_rng(11)
be=importlib.import_module('blind-explicit'); be.rng=rng
t=sp.symbols('t'); XX=(t,)+X; eta=np.diag([-1,1,1,1])
h0=(randTT(1)+randTT(2)/2+randTT(3)/3)/10; v0=(randTT(1)/2+randTT(2)+randTT(3)/3)/10
lap=lambda M: M.applyfunc(lambda q: sp.expand(sum(sp.diff(q,v,2) for v in X)))
def evolve(a,b):
    H=a+t*b; A,B,fa=a,b,1
    for n_ in range(1,3):
        A,B=lap(A),lap(B); H+=A*t**(2*n_)/sp.factorial(2*n_)+B*t**(2*n_+1)/sp.factorial(2*n_+1)
    return H.applyfunc(sp.expand)
def W(a,b):
    H=sp.zeros(4); H[1:,1:]=evolve(a,b)
    box=(sp.diff(H,t,2)-sum((sp.diff(H,v,2) for v in X),sp.zeros(4))).applyfunc(sp.expand); assert box==sp.zeros(4)
    r2=sum(v*v for v in X); ze=[(1-r2-t**2)/2]+[-t*v for v in X]
    LH=sp.Matrix(4,4,lambda i,j: sp.expand(sum(ze[k]*sp.diff(H[i,j],XX[k])+H[k,j]*sp.diff(ze[k],XX[i])+H[i,k]*sp.diff(ze[k],XX[j]) for k in range(4))))
    at0=lambda M: M.applyfunc(lambda q: sp.expand(q).subs(t,0))
    def arr(M):
        f=[[fn(at0(M)[i,j]) for j in range(4)] for i in range(4)]
        g=[[[fn(sp.diff(M[i,j],XX[k]).subs(t,0)) for k in range(4)] for j in range(4)] for i in range(4)]
        return f,g
    F1,D1=arr(H); F2,D2=arr(LH)
    e=eta.astype(float); E=lambda s: np.einsum(s,e,e,e)
    P=(np.einsum('ae,fb,cd->abcdef',e,e,e)-.5*np.einsum('ad,be,fc->abcdef',e,e,e)-.5*np.einsum('ab,cd,ef->abcdef',e,e,e)
       -.5*np.einsum('bc,ae,fd->abcdef',e,e,e)+.5*np.einsum('bc,ad,ef->abcdef',e,e,e))
    tot=0
    for q_,rk in zip(rw,rg):
        p=rk*n; a1=np.array([[f(p) for f in x] for x in F1]);a2=np.array([[f(p) for f in x] for x in F2])
        d1=np.array([[[f(p) for f in y] for y in x] for x in D1]);d2=np.array([[[f(p) for f in y] for y in x] for x in D2])
        cur=np.einsum('bcdef,bcp,efdp->p',P[0],a2,d1)-np.einsum('bcdef,bcp,efdp->p',P[0],a1,d2)
        tot+=q_*rk**2*np.sum(w*cur)
    return tot
Z=sp.zeros(3)
def lhs(a,b):
    hf=[[fn(a[i,j]) for j in range(3)] for i in range(3)]
    dh=[[[fn(sp.diff(a[i,j],X[k])) for k in range(3)] for j in range(3)] for i in range(3)]
    dd=[[[[fn(sp.diff(a[i,j],X[k],X[q])) for q in range(3)] for k in range(3)] for j in range(3)] for i in range(3)]
    kk=fn(sum((b[i,j]/2)**2 for i in range(3) for j in range(3))); hh=fn(sum(a[i,j]**2 for i in range(3) for j in range(3))); src=[]; I=0
    for q_,rk in zip(rw,rg):
        p=rk*n; H=np.array([[f(p) for f in x] for x in hf]); D=np.array([[[f(p) for f in y] for y in x] for x in dh]); DD=np.array([[[[f(p) for f in c] for c in y] for y in x] for x in dd])
        src.append(np.sum(w*(kk(p)-second(lambda e: scalarR(H,D,DD,e))))/(4*np.pi)); I+=q_*rk**2*np.sum(w*hh(p))
    hrr=fn(xx(a))(n)
    return 4*AV2(None,np.array(src),0*TH,hf), I-.5*np.sum(w*hrr**2)
if __name__=='__main__':
    for nm,a,b in (('momentum',Z,v0),('metric',h0,Z),('both',h0,v0)):
        l_,c=lhs(a,b); e_=W(a,b)
        print('%-9s 4(A2-2V2)=%.9f  corrections=%.9f  W_cov=%.9f  ratio (4(A2-2V2)-corr)/W_cov = %.8f'%(nm,l_,c,e_,(l_-c)/e_))
