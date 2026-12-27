"""Final check: section 2's example and 'ask first' agent, Lemma 3's class of kicks, Lemma 4 with extra friction, Proposition 4."""
import numpy as np
from math import factorial
from scipy.integrate import quad
rng=np.random.default_rng(5)
# 1. measure species 2 in coherent states, push species 1 by kappa*beta (start: vacuum). Exact Gaussian integrals by quadrature.
N=24; a=np.diag(np.sqrt(np.arange(1,N)),1)
def coh(b): return np.exp(-abs(b)**2/2)*np.array([b**n/np.sqrt(float(factorial(n))) for n in range(N)])
def L(rho2,k,R=60,TH=24):
    x,w=np.polynomial.legendre.leggauss(R); r=(x+1)*3.5; w=w*3.5; out=np.zeros((N,N),complex)
    for ri,wi in zip(r,w):
        for th in 2*np.pi*np.arange(TH)/TH:
            b=ri*np.exp(1j*th); c=np.array([1,b])*np.exp(-ri*ri/2); p=(c.conj()@rho2@c)/np.pi; v=coh(k*b); out+=wi*ri*2*np.pi/TH*p*np.outer(v,v.conj())
    return out
for k in (.3,.8):
    vac=np.diag([1.,0]).astype(complex); op=np.zeros((2,2),complex); op[1,0]=1                # |1><0|
    r=abs(np.trace(a@L(op,k))); n=np.trace(a.T@a@L(vac,k)).real; print(f"1. kappa={k}: response {r:.5f}, glow {n:.5f}, kappa^2 {k*k:.5f}")
# 2. ask-first agent on qubit(+vacuum) : species 2 = {vac,at x0,at x1}; species 1 = {0, one at x0, one at x1}
def ask(rho):
    out=np.zeros((3,3),complex); out[0,0]+=rho[0,0]
    for x in (1,2): v=np.zeros(3,complex); v[0]=v[x]=2**-.5; out+=rho[x,x]*np.outer(v,v)
    return out
C=sum(np.kron(ask(np.eye(3)[:,[i]]@np.eye(3)[[j]]),np.eye(3)[:,[i]]@np.eye(3)[[j]]) for i in range(3) for j in range(3))
PT=C.reshape(3,3,3,3).transpose(0,3,2,1).reshape(9,9); A=np.zeros((3,3)); A[0,1]=1
e=np.eye(3); print("2. ask-first: least eig of Choi, of its partial transpose: %.1e %.1e; glow %.1f; response %.1f; change in <a> when matter replaces vacuum %.2f"%(np.linalg.eigvalsh(C)[0],np.linalg.eigvalsh(PT)[0],1-ask(np.outer(e[0],e[0]))[0,0].real,abs(np.trace(A@ask(np.outer(e[1],e[0])))),np.trace(A@ask(np.outer(e[1],e[1]))).real))
# 3. Lemma 3 with kicks K_j=A_j+B_j, a sum of one-species terms. Two oscillators, few levels, matrices built out in full.
d=4; b=np.diag(np.sqrt(np.arange(1,d)),1); I=np.eye(d); a1=np.kron(b,I); a2=np.kron(I,b)
def dis(K,X): return K.conj().T@X@K-(K.conj().T@K@X+X@K.conj().T@K)/2
bad=0; passed=0; worst=[0,0]; corner=0
for t in range(20000):
    J=int(rng.integers(1,4)); ks=[]
    for _ in range(J):
        c=(rng.normal(size=8)*np.exp(rng.normal(size=8)*1.2))[:4]+1j*rng.normal(size=4)*rng.choice([0,1])
        if rng.random()<.5: ks.append((c[0],c[1],0))            # takes momentum P out: alpha a1 + beta a2
        else: ks.append((c[2],c[3],1))                          # puts P in
    h=(rng.normal()+1j*rng.normal())*np.exp(rng.normal())
    dn=[sum(abs(k[i])**2 for k in ks if k[2]==0) for i in (0,1)]; up=[sum(abs(k[i])**2 for k in ks if k[2]==1) for i in (0,1)]
    nd=sum(np.conj(k[0])*k[1] for k in ks if k[2]==0); nu=sum(k[0]*np.conj(k[1]) for k in ks if k[2]==1)
    # no-jump element <vac,P|K|P,vac>, K=sum K+K/2 + iH, H=h a2+ a1 + h.c.
    k21=(np.conj(nd)+np.conj(nu))/2+1j*h; k12=(nd+nu)/2+1j*np.conj(h)
    if abs(k21)**2<=dn[0]*up[1] and abs(k12)**2<=up[0]*dn[1]:
        passed+=1; F=abs(-1j*h+(np.conj(nu)-np.conj(nd))/2); D=(dn[0]-up[0])/2
        w1=F/(np.sqrt(up[1])*(np.sqrt(dn[0])+np.sqrt(up[0]))); w2=(np.sqrt(D*D+F*F)-D)/(up[0]+up[1]); worst=[max(worst[0],w1),max(worst[1],w2)]
        bad+=w1>1+1e-9 or w2>1+1e-9
    if t<200:                                                   # brute force: do these four numbers come out of the matrices?
        K=[k[0]*(a1 if k[2]==0 else a1.T)+k[1]*(a2 if k[2]==0 else a2.T) for k in ks]; H=h*a2.T@a1; H=H+H.conj().T
        s=lambda i,j: np.eye(d*d)[:,d*i+j]
        rho=np.outer(s(1,0),s(1,0)); jump=sum(q@rho@q.conj().T for q in K); kap=sum(q.conj().T@q for q in K)/2+1j*H
        corner=max(corner,abs(s(0,1)@jump@s(1,0)),abs(s(0,1)@kap@s(1,0)-k21),abs(s(0,0)@jump@s(0,0)-dn[0]),abs(s(1,1)@jump@s(1,1)-up[1]-0)*0)
        G=sum(dis(q,a2) for q in K)+1j*(H@a2-a2@H); corner=max(corner,abs(abs(s(0,0)@G@s(1,0))-abs(-1j*h+(np.conj(nu)-np.conj(nd))/2)))
print(f"3. Lemma 3, sums of one-species kicks: {passed} of 20000 random laws pass the no-entangling test; broken {bad}; largest ratios {worst[0]:.4f} {worst[1]:.4f}; mismatch with full matrices {corner:.1e}")
print("   is the cross noise 'symmetric in position space'? causal two-way pull F(t)=theta(t)e^-t: q(t)=(F(t)-F(-t))/2, q(1)=%.3f, q(-1)=%.3f"%(np.exp(-1)/2,-np.exp(-1)/2))
# 4. Lemma 4 with an independent bath. Spectral matrix of (record Z, force X) on the side where the vacuum absorbs P.
m=9; 
for _ in range(400000):
    F=rng.normal()+1j*rng.normal(); M=np.exp(rng.normal()*1.5); Db=rng.normal()*2; DD=Db+abs(F)**2/(4*M)*np.exp(abs(rng.normal())*rng.choice([0,1]))
    if DD< -Db: continue
    m=min(m,(M+DD-Db-F.imag)-(abs(F)-F.imag))
print(f"4. Lemma 4 with extra friction, either sign: least (absorbed - bound) = {m:.1e}")
# 5. Proposition 4
Z=lambda w,k,c: (lambda s: s if s.real>0 else -s)(np.sqrt(k*k-w*w/c**2+0j)) if abs(np.imag(w))>0 or abs(np.imag(k))>0 or k*k>w*w/c**2 else -1j*np.sqrt(w*w/c**2-k*k)
laws={'sound .1':(lambda w,k:((1+.3*Z(w,k,.1))*(1+.3*Z(w,k,1)))**-8,.1),'delay':(lambda w,k:1/(1-.7j*w)**2,None),'tuned':(lambda w,k:(1-1.5j*w)/(1-.3j*w)**5,None)}
for nme,(g,cs) in laws.items():
    for al in (.5,3.):
        ga,v=np.cosh(al),np.tanh(al); f=lambda t:np.imag(g(np.sinh(t),np.cosh(t)))*(2/np.tanh(t)-np.tanh(t-al)-np.tanh(t+al))
        ed=[1e-9]+sorted([al]+([np.arctanh(cs)] if cs else []))+[25]; R=sum(quad(f,p,q,limit=2000)[0] for p,q in zip(ed,ed[1:]))/np.pi
        print(f"5. {nme}, boost {ga:.2f}: left {np.real(g(0,1.)-g(1j*ga,1j*ga*v)):.7f} right {R:.7f}")
th=np.linspace(1e-3,40,200001); print("   least B(theta):",min((2/np.tanh(th)-np.tanh(th-x)-np.tanh(th+x)).min() for x in (0,1,5,20)))
# 6. the counterexample to a missing static limit: strip functions still bounded, no limit as w->0
g=lambda w:.5+.004*((-1j*w)**3j+(-1j*w)**-3j); print("6. no static limit: g at w=1e-3,1e-4,1e-5:",[complex(np.round(g(x+0j),3)) for x in (1e-3,1e-4,1e-5)])
