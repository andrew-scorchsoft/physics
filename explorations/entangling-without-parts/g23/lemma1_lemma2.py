"""Independent checks of G23 Lemma 1 (PPT inequality) and Lemma 2 (count over boosts)."""
import numpy as np
rng=np.random.default_rng(1)
def rnd(d): 
    G=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); return G
# --- Lemma 1: random block matrices X=[[P,R],[R^+,Q]]>=0 are the general PT of the output.
# also impose un-transposed positivity by mixing: random measure-and-prepare channels.
D=5                                 # truncated Fock levels per mode, two modes g,h
a=np.diag(np.sqrt(np.arange(1,D)),1); I=np.eye(D)
ag=np.kron(a,I); ah=np.kron(I,a)
worst=0
for t in range(1500):
    # measure-and-prepare: POVM on 2-dim span{vac,psi}, prepare random pure states -> separable output
    K=rng.integers(1,6); S=0; E=[]
    for k in range(K):
        v=rng.normal(size=2)+1j*rng.normal(size=2); v*=10**rng.uniform(-2,1,size=2); E.append(np.outer(v,v.conj()))
    S=sum(E); w,U=np.linalg.eigh(S); Si=U@np.diag(w**-.5)@U.conj().T if w[0]>1e-12 else None
    if Si is None: continue
    E=[Si@e@Si for e in E]
    P=Q=R=0
    for e in E:
        # low levels only so that the a a^+ = 1+n identity is exact below the cut-off
        c=np.zeros((D,D),complex); c[:3,:3]=(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))*10**rng.uniform(-2,0,size=(3,3))
        c=c.ravel()/np.linalg.norm(c); s=np.outer(c,c.conj())
        P=P+e[0,0]*s; Q=Q+e[1,1]*s; R=R+e[0,1]*s     # tr(E|psi><vac|)=<vac|E|psi>
    lhs=abs(np.trace(ag@ah@R))**2
    nh=np.trace(ah.conj().T@ah@P).real; ng=np.trace(ag.conj().T@ag@Q).real
    worst=max(worst,lhs/(nh*(1+ng)))
print("Lemma 1: worst lhs/rhs over random non-entangling maps =",round(worst,4),"(must be <=1)")
# control: SWAP (entangling with helper): vac->vac dark, psi=|1_g 1_h> -> itself
e0=np.zeros(D*D);e0[0]=1; e1=np.zeros(D*D);e1[D+1]=1
R=np.outer(e1,e0); print("control, SWAP: response",abs(np.trace(ag@ah@R)),"vacuum number 0 -> bound violated, as it should be")
# heterodyne example: beta~Husimi Q; response kappa, glow kappa^2
b=(rng.normal(size=10**6)+1j*rng.normal(size=10**6))/np.sqrt(2)
# <vac|E_beta|1>=beta* e^-|b|^2/pi  ; response = kappa*E[|beta|^2]
print("oscillator example: response/kappa=",np.mean(abs(b)**2).round(3)," glow/kappa^2=",np.mean(abs(b)**2).round(3))
# --- Lemma 2 by Monte Carlo over Lorentz transformations, d=3, thermal-like and shell occupations
def lem2(m,n,Npk=4000,Nk=0,etamax=9):
    # packet: |h|^2 dmu = uniform prob on a ball centred at (0,0,1), radius .9 (k_z>0)
    q=rng.normal(size=(Npk,3)); q/=np.linalg.norm(q,axis=1)[:,None]; q*=.9*rng.random((Npk,1))**(1/3); q+= [0,0,1.]
    E=np.sqrt(m*m+(q**2).sum(1)); Em=np.mean(E**-3.)
    eta=np.linspace(0,etamax,6000); w=4*np.pi*np.sinh(eta)**2*np.cosh(eta)
    f=np.array([np.mean(n(E*np.cosh(x)+q[:,2]*np.sinh(x))) for x in eta])   # occupations isotropic: turns drop out
    left=np.trapezoid(w*f,eta)
    k=np.linspace(1e-6,400,400000); Nn=np.trapezoid(4*np.pi*k**2/(2*np.pi)**3*n(np.sqrt(k*k+m*m)),k)
    return left/((2*np.pi)**3*Em*Nn)
for m in (0,1): print("Lemma 2, m=%d: lhs/rhs ="%m,[round(lem2(m,(lambda E,T=T:np.exp(-E/T))),3) for T in (.5,2,20)])
