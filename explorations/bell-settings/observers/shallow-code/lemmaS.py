import numpy as np, itertools
rng=np.random.default_rng(5)
Hd=np.array([[1,1],[1,-1]])/np.sqrt(2); Sg=np.diag([1,1j]); I2=np.eye(2)
def gate1(g,i,m):
    M=np.eye(1)
    for j in range(m): M=np.kron(M,g if j==i else I2)
    return M
def cnot(c,t,m):
    P0=np.diag([1,0]);P1=np.diag([0,1]);X=np.array([[0,1],[1,0]])
    A=np.eye(1);B=np.eye(1)
    for j in range(m):
        A=np.kron(A,P0 if j==c else I2); B=np.kron(B,P1 if j==c else (X if j==t else I2))
    return A+B
def randcliff(m,L):
    U=np.eye(2**m,dtype=complex)
    for _ in range(L):
        r=rng.integers(3)
        if r==0: U=gate1(Hd,rng.integers(m),m)@U
        elif r==1: U=gate1(Sg,rng.integers(m),m)@U
        else:
            c,t=rng.choice(m,2,replace=False); U=cnot(c,t,m)@U
    return U
worst=0
import sys
Tg=np.diag([1,np.exp(1j*np.pi/4)])
if len(sys.argv)>1: Sg=Tg
for n,a in [(2,0),(2,1),(3,1),(3,2),(2,2)]:
  for trial in range(20):
    m=n+a; U=randcliff(m,60)
    # Bob effects on his n qubits (ancillas last, in |0>)
    Fs=[]
    for b in range(2**m):
        v=U.conj().T[:,b].reshape(2**n,2**a)[:,0]   # <0_anc| U^dag |b>
        Fs.append(np.outer(v,v.conj()))
    Es=[F.T for F in Fs]
    def proj(basis_mat,x):
        v=np.eye(1)
        for i in range(n): v=np.kron(v,basis_mat[:,x[i]][:,None])
        return v@v.conj().T
    Xb=Hd; Zb=I2
    xs=list(itertools.product([0,1],repeat=n))
    PX=np.array([[np.real(np.trace(proj(Xb,x)@E))/2**n for E in Es] for x in xs])
    PZ=np.array([[np.real(np.trace(proj(Zb,z)@E))/2**n for E in Es] for z in xs])
    Pb=PX.sum(0)
    joint=np.zeros((len(xs),len(xs)))
    for bi in range(len(Es)):
        if Pb[bi]<1e-12: continue
        joint+=np.outer(PX[:,bi],PZ[:,bi])/Pb[bi]
    worst=max(worst,np.abs(joint-1/4**n).max())
print("max deviation of (x,z) marginal from uniform under the coupling:",worst)
