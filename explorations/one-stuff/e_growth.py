"""Route E: does operator growth ('pull') follow energy, or inner dynamics?  Exact, finite size.

Majoranas chi_j (chi^2=1), N of them.  Probe state A = e^{-tau H} O e^{-(beta/2-tau) H}, normalised.
Size S(A) = mean number of Majoranas in A, minus the same for rho^{1/2} (Qi-Streicher, without the overall factor).
Evolution A(t)=e^{iHt} A e^{-iHt}.  'Pull' = S''.  Energy added eps = tr(A^+ H A) - tr(rho H).
Models, all with E[J] normalised only through an overall scale:
  SYK4 chaotic | COM4 commuting quartic, not chaotic (COM4pm: equal-size couplings, random signs) | SYK2 free | MIX = SYK4 + SYK2
Run: OMP_NUM_THREADS=1 python3 e_growth.py
"""
import numpy as np, itertools, sys, os
from scipy.optimize import brentq
N=int(os.environ.get("NMAJ",14)); D=2**(N//2)
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.+0j,-1]);I=np.eye(2)
def kron(l):
    m=np.eye(1)
    for a in l:m=np.kron(m,a)
    return m
chi=[]
for k in range(N//2):
    for P in (X,Y): chi.append(kron([Z]*k+[P]+[I]*(N//2-k-1)))
# each chi is a signed permutation: chi A chi quickly
perm=[np.argmax(abs(c),1) for c in chi]; ph=[c[np.arange(D),p] for c,p in zip(chi,perm)]
def conj(j,A):  # chi_j A chi_j
    p,f=perm[j],ph[j]
    return (f[:,None]*A[p][:,p])*f.conj()[None,:]
def sz(A,sgn):  # size superoperator on A of fermion parity sgn (+1 even, -1 odd)
    return 0.5*(N*A-sgn*sum(conj(j,A) for j in range(N)))
ip=lambda a,b:np.vdot(a,b)
def H_model(kind,rng,mix=0.5):
    H=np.zeros((D,D),complex)
    if kind in('SYK4','MIX'):
        H=syk4(rng)
    if kind=='SYK2' or kind=='MIX':
        h=np.zeros((D,D),complex)
        for a,b in itertools.combinations(range(N),2): h+=1j*rng.normal()*pair[a,b]
        h/=np.sqrt(N-1)*1.0
        H=h if kind=='SYK2' else np.sqrt(1-mix)*H+np.sqrt(mix)*h
    if kind[:4]=='COM4':
        x=[1j*pair[2*k,2*k+1] for k in range(N//2)]
        for a,b in itertools.combinations(range(N//2),2): H+=(rng.choice([-1,1]) if kind=='COM4pm' else rng.normal())*x[a]@x[b]
        H/=np.sqrt(N//2-1)
    return (H+H.conj().T)/2
pair={(a,b):chi[a]@chi[b] for a,b in itertools.combinations(range(N),2)}
# signed-permutation form for fast quartic sums
def sp(M): p=np.argmax(abs(M),1); return p,M[np.arange(D),p]
pp={k:sp(v) for k,v in pair.items()}
def syk4(rng):
    H=np.zeros((D,D),complex); r=np.arange(D)
    from math import comb
    for a,b,c,d in itertools.combinations(range(N),4):
        p1,f1=pp[a,b];p2,f2=pp[c,d]
        H[r,p2[p1]]+=rng.normal()*f1*f2[p1]
    return H/np.sqrt(comb(N-1,3))
# every model: sum of J^2 over terms containing a given Majorana = 1, so <omega^2>_{T=inf} = 4 for each psi.

class Sys:
    def __init__(s,H):
        s.e,s.U=np.linalg.eigh(H); s.H=H; s.D=len(s.e)
    def f(s,g): return (s.U*g(s.e))@s.U.conj().T
    def th(s,beta):
        w=np.exp(-beta*(s.e-s.e[0])); s.beta=beta; s.Zb=w.sum(); s.Eb=(w*s.e).sum()/s.Zb
        r=s.f(lambda e:np.exp(-beta*(e-s.e[0])/2))/np.sqrt(s.Zb); s.S0=ip(r,sz(r,1)).real; return s
    def probe(s,O,tau,sgn):
        A=s.f(lambda e:np.exp(-tau*(e-s.e[0])))@O@s.f(lambda e:np.exp(-(s.beta/2-tau)*(e-s.e[0])))
        return A/np.linalg.norm(A)
    def evo(s,A,t):
        u=s.f(lambda e:np.exp(1j*e*t)); return u@A@u.conj().T
    def eps(s,A): return ip(A,s.H@A).real-s.Eb
    def S012(s,A,sgn):
        c=lambda M:1j*(s.H@M-M@s.H)
        A1=c(A);A2=c(A1);SA=sz(A,sgn)
        return ip(A,SA).real-s.S0, 2*ip(SA,A1).real, 2*ip(A1,sz(A1,sgn)).real+2*ip(SA,A2).real

def self_test():
    rng=np.random.default_rng(1);s=Sys(H_model('SYK4',rng)).th(1.0);A=s.probe(chi[0],0.1,-1)
    h=1e-3;v=[s.S012(s.evo(A,t),-1) for t in(-h,0,h)]
    print('S\'\' check: commutator %.6f, finite difference %.6f'%(v[1][2],(v[0][0]-2*v[1][0]+v[2][0])/h**2))
    print('size of chi0 chi1 chi2 =',ip(chi[0]@chi[1]@chi[2],sz(chi[0]@chi[1]@chi[2],-1)).real/D)
