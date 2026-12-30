"""Referee's independent rebuild of the dRGT 2->2 tree amplitudes (m=Mpl=1). Shares no code or variables with drgt_amp.py.
Symmetric vierbein e = 1+phi, g = e.eta.e. In these variables the whole dRGT potential is e2(phi)+a3 e3(phi)+a4 e4(phi)
and sqrt(g)R is, up to a total derivative, the teleparallel torsion scalar. Prints A(t)=P/(1-t)+a0+a1 t against coeffs.py."""
import os; os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np, itertools, sympy as sp, time
eta=np.diag([-1.,1,1,1])                       # mostly plus
# --- (c3,d5) -> (a3,a4): expand -sqrt(-g)V(g,h)/8 for diagonal phi, h=2phi+phi^2 ---
def potential():
    x=sp.symbols('x1:5');c,d,z=sp.symbols('c d z'); g=[(1+z*y)**2 for y in x]; u=[1-1/w for w in g]
    p=lambda n:sum(w**n for w in u)
    V=p(2)-p(1)**2+(2*c+sp.Rational(1,2))*p(3)+(-3*c-sp.Rational(1,2))*p(2)*p(1)+c*p(1)**3+(-6*d+sp.Rational(3,2)*c+sp.Rational(5,16))*p(4)\
      +(8*d-sp.Rational(3,2)*c-sp.Rational(1,4))*p(3)*p(1)+(3*d-sp.Rational(3,4)*c-sp.Rational(1,16))*p(2)**2+(-6*d+sp.Rational(3,4)*c)*p(2)*p(1)**2+d*p(1)**4
    # series by substituting u=1-(1+z y)^-2 truncated at z^4
    ser={y:2*z*y-3*z**2*y**2+4*z**3*y**3-5*z**4*y**4 for y in x}
    us=sp.symbols('u1:5'); W=V.subs(dict(zip(u,us)))  # may not match structurally; rebuild explicitly
    p=lambda n:sum(ser[y]**n for y in x)
    V=p(2)-p(1)**2+(2*c+sp.Rational(1,2))*p(3)+(-3*c-sp.Rational(1,2))*p(2)*p(1)+c*p(1)**3+(-6*d+sp.Rational(3,2)*c+sp.Rational(5,16))*p(4)\
      +(8*d-sp.Rational(3,2)*c-sp.Rational(1,4))*p(3)*p(1)+(3*d-sp.Rational(3,4)*c-sp.Rational(1,16))*p(2)**2+(-6*d+sp.Rational(3,4)*c)*p(2)*p(1)**2+d*p(1)**4
    L=sp.Poly(sp.expand(-sp.prod([1+z*y for y in x])*V/8),z)
    e=lambda n:sum(sp.prod(k) for k in itertools.combinations(x,n))
    C={n:L.coeff_monomial(z**n) for n in(2,3,4)}
    a3=sp.Poly(C[3],*x).coeff_monomial(x[0]*x[1]*x[2]); a4=sp.Poly(C[4],*x).coeff_monomial(x[0]*x[1]*x[2]*x[3])
    assert sp.expand(C[2]-e(2))==0 and sp.expand(C[3]-a3*e(3))==0 and sp.expand(C[4]-a4*e(4))==0   # ghost-free structure checked
    return sp.expand(a3),sp.expand(a4)
# --- multilinear algebra: dict {subset mask: array} ---
def mul(sub,A,B):
    o={}
    for a,x in A.items():
        for b,y in B.items():
            if not a&b: v=np.einsum(sub,x,y); o[a|b]=o[a|b]+v if a|b in o else v
    return o
def add(*T):
    o={}
    for c,A in T:
        for a,x in A.items(): o[a]=o[a]+c*x if a in o else c*x
    return o
def action(ph,ks,a3,a4):
    """ph: phi_{a mu} both lower; ks lower. returns coefficient of every field once in L=-sig*T/2... + e2+a3e3+a4e4"""
    n=len(ph);full=(1<<n)-1;I={0:np.eye(4,dtype=complex)}
    f={1<<i:eta@p for i,p in enumerate(ph)}                       # phi^a_mu
    E=I;P=I
    for r in range(1,n+1): P=mul('ab,bc->ac',P,f);E=add((1,E),((-1)**r,P))   # inverse vierbein E^mu_a
    tr=[];P=I
    for r in range(4): P=mul('ab,bc->ac',P,f);tr.append({k:np.trace(v) for k,v in P.items()})
    m=lambda a,b:mul(',->',a,b)
    e1=tr[0];e2=add((.5,m(e1,e1)),(-.5,tr[1]));e3=add((1/3,m(e2,e1)),(-1/3,m(e1,tr[1])),(1/3,tr[2]))
    e4=add((.25,m(e3,e1)),(-.25,m(e2,tr[1])),(.25,m(e1,tr[2])),(-.25,tr[3]))
    det=add((1,{0:np.array(1+0j)}),(1,e1),(1,e2),(1,e3),(1,e4))
    T={}
    for i,p in enumerate(ph):
        u=eta@p; d=1j*np.einsum('m,an->amn',ks[i],u); T[1<<i]=d-d.transpose(0,2,1)
    F=mul('amn,mb->abn',T,E);F=mul('abn,nc->abc',F,E)              # flat T^a_{bc}
    lo={k:np.einsum('ad,dbc->abc',eta,v) for k,v in F.items()}
    up={k:np.einsum('abc,bd,ce->ade',v,eta,eta) for k,v in F.items()}  # T^{a bc}
    v={k:np.einsum('aba->b',x) for k,x in F.items()}
    S=add((.25,mul('abc,abc->',up,lo)),(.5,mul('abc,cba->',up,lo)),(-1,mul('a,a->',v,{k:eta@x for k,x in v.items()})))
    L=add((-.5,m(det,S)),(1,e2),(a3,e3),(a4,e4))
    return complex(L.get(full,0))
B=[]
for a in range(4):
    for b in range(a,4): e=np.zeros((4,4));e[a,b]=e[b,a]=1 if a==b else .5**.5;B.append(e)
def hess(k): return np.array([[action([x,y],[k,-k],0,0) for y in B] for x in B])
_q0=hess(np.zeros(4));_I=np.eye(4);_d=[hess(_I[a])-_q0 for a in range(4)]
_Q=np.array([[_d[a] if a==b else (hess(_I[a]+_I[b])-_q0-_d[a]-_d[b])/2 for b in range(4)] for a in range(4)])
prop=lambda k:np.linalg.inv(_q0+np.einsum('a,b,abij->ij',k,k,_Q))
# --- states: rest-frame spin-2 tensors, boosted along z, rotated; analytic in s ---
def rest(l):
    v={1:np.array([0,-1,-1j,0])/2**.5,-1:np.array([0,1,-1j,0])/2**.5,0:np.array([0,0,0,1.+0j])};o=lambda a,b:np.outer(v[a],v[b])
    return {2:o(1,1),1:(o(1,0)+o(0,1))/2**.5,0:(o(1,-1)+o(-1,1)+2*o(0,0))/6**.5,-1:(o(-1,0)+o(0,-1))/2**.5,-2:o(-1,-1)}[l]
def state(l,E,p,c,s,out):
    L=np.eye(4,dtype=complex);L[0,0]=L[3,3]=E;L[0,3]=L[3,0]=p
    R=np.eye(4,dtype=complex);R[1,1]=R[3,3]=c;R[1,3]=s;R[3,1]=-s
    e=rest(l); e=e.conj() if out else e
    M=R@L; return eta@(M@e@M.T)@eta, eta@(M@np.array([1,0,0,0]))
Z=None
def amp(s,t,l1,l2,a3,a4):
    global Z
    if Z is None:                                                 # normalise: S2=Z^2*(-(k^2+1))/2-type residue
        h=rest(2);f=lambda w:action([h,h.conj()],[np.array([w,0,0,0.]),np.array([-w,0,0,0.])],0,0).real
        z0=f(0.);z2=(f(1.3)-z0)/1.69; assert abs(z0+z2)<1e-12 and z2>0; Z=z2**-.5
    E=np.sqrt(s+0j)/2;p=np.sqrt(s-4+0j)/2;c=1+2*t/(s-4);sn=np.sqrt(1-c*c+0j)
    q=[state(l1,E,p,1,0,0),state(l2,E,p,-1,0,0),state(l1,E,p,c,sn,1),state(l2,E,p,-c,-sn,1)]
    h=[x[0] for x in q];k=[q[0][1],q[1][1],-q[2][1],-q[3][1]]
    M=action(h,k,a3,a4)
    for i,j,u,v in((0,1,2,3),(0,2,1,3),(0,3,1,2)):
        Q=k[i]+k[j]
        J1=np.array([action([h[i],h[j],b],[k[i],k[j],-Q],a3,a4) for b in B]);J2=np.array([action([h[u],h[v],b],[k[u],k[v],Q],a3,a4) for b in B])
        M-=J1@prop(Q)@J2
    return M*Z**4
def arc(t,l1,l2,a3,a4,R=50.,n=14):
    z=R*np.exp(2j*np.pi*(np.arange(n)+.5)/n);c=2-t/2
    return np.mean([(amp(c+x,t,l1,l2,a3,a4)+amp(c+x,t,l1,-l2,a3,a4))/x**2 for x in z])/2
if __name__=="__main__":
    import sys;sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../scouts/fields'))
    from coeffs import F
    t0=time.time();a3,a4=potential();print("a3 =",a3," a4 =",a4,flush=True)
    fa=sp.lambdify(sp.symbols('c d'),(a3,a4))
    w=0
    for c,d,t in((0,0,-3.),(.23,-.05,-36.),(-.4,.3,-64.),(.19,-.025,-64.),(.7,-.2,-9.)):
        for h,C in F.items():
            v=arc(t,*h,*map(float,fa(c,d)),R=8*(4-t));k=np.array([1,c,c*c,d])@C;ref=k[0]/(1-t)+k[1]+k[2]*t
            w=max(w,abs(v-ref)/abs(ref));print(c,d,t,h,"mine %.8f  coeffs.py %.8f"%(v.real,ref),flush=True)
        v=arc(t,2,2,*map(float,fa(c,d)),R=8*(4-t));print(c,d,t,(2,2),"mine %.8f  1/(1-t) %.8f"%(v.real,1/(1-t)))
    print("worst relative difference %.1e"%w,"time %.0fs"%(time.time()-t0))
